#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 7: molecular docking (paper Fig7 / Table1).
CB-Dock2 web unreachable from this host -> local AutoDock Vina (same engine CB-Dock2 wraps).
Receptor prep: OpenBabel (H add + Gasteiger + AD types); ligand: meeko from PubChem 3D SDF.
Box: co-crystal ligand centroid if present else CA centroid, 25 A cube (CB-Dock2-like cavity box).
"""
import json, os, re, sys, time
import numpy as np
import pandas as pd
from openbabel import openbabel as ob
from rdkit import Chem
from meeko import MoleculePreparation, PDBQTWriterLegacy
from vina import Vina
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"
FIG = f"{RES}/figs"
os.makedirs(f'{DATA}/pdb', exist_ok=True)
os.makedirs(f'{RES}/dock', exist_ok=True)

from config import CFG
TARGETS = [(r[0], r[1], (r[2] if len(r) > 2 else None)) for r in CFG['docking_targets']]  # gene, PDB, optional paper affinity
AA3 = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def _coords(path, first_model_only=False):
    pts, meta = [], []
    inmodel = False
    for l in open(path):
        if l.startswith('MODEL'):
            inmodel = True
            if first_model_only and pts: break
        if l.startswith(('ATOM', 'HETATM')):
            try:
                pts.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
            except Exception:
                continue
            meta.append((l[21:22].strip(), l[22:26].strip(), l[17:20].strip()))
        if l.startswith('ENDMDL') and first_model_only:
            break
    return np.array(pts), meta

def residue_contacts(rec_pdbqt, lig_pdbqt, cutoff=4.5):
    rc, rm = _coords(rec_pdbqt)
    lc, _ = _coords(lig_pdbqt, first_model_only=True)
    if len(rc) == 0 or len(lc) == 0:
        return set()
    from scipy.spatial import cKDTree
    tree = cKDTree(rc)
    idx = tree.query_ball_point(lc, cutoff)
    out = set()
    for hits in idx:
        for i in hits:
            ch, rn, rname = rm[i]
            if rname in AA3:
                out.add(f'{rname}{rn}{ch}')
    return out

def fetch_pdb(pid):
    path = f'{DATA}/pdb/{pid}.pdb'
    if not os.path.exists(path) or os.path.getsize(path) < 1000:
        os.system(f'curl -sL --max-time 90 -o {path} "https://www.ebi.ac.uk/pdbe/entry-files/download/pdb{pid}.ent"')
    return path

def clean_pdb(path):
    prot, het = [], []
    title = ''
    for line in open(path, errors='replace'):
        if line.startswith('TITLE'): title += line[10:].strip() + ' '
        if line.startswith('ATOM'):
            resn = line[17:20].strip()
            alt = line[16]
            if resn in AA3 and alt in (' ', 'A'):
                prot.append(line[:16] + ' ' + line[17:])
        elif line.startswith('HETATM'):
            resn = line[17:20].strip()
            if resn not in ('HOH', 'WAT'):
                het.append(line)
    return prot, het, title.strip()

def centroid(lines):
    xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lines])
    return xyz.mean(axis=0) if len(xyz) else None

def receptor_pdbqt(prot_lines, out):
    tmp = out.replace('.pdbqt', '_clean.pdb')
    with open(tmp, 'w') as fh:
        fh.write(''.join(prot_lines) + 'END\n')
    conv = ob.OBConversion()
    conv.SetInAndOutFormats('pdb', 'pdbqt')
    conv.AddOption('r', ob.OBConversion.OUTOPTIONS)  # rigid receptor: no ROOT/BRANCH tree
    mol = ob.OBMol()
    conv.ReadFile(mol, tmp)
    mol.AddHydrogens()
    cm = ob.OBChargeModel.FindType('gasteiger')
    cm.ComputeCharges(mol)
    conv.WriteFile(mol, out)
    return out

def ligand_pdbqt():
    out = f'{RES}/dock/bap.pdbqt'
    mol = Chem.SDMolSupplier(f'{DATA}/bap_3d.sdf', removeHs=False)[0]
    prep = MoleculePreparation()
    setups = prep.prepare(mol)
    s, ok, err = PDBQTWriterLegacy.write_string(setups[0])
    if not ok: raise RuntimeError(err)
    open(out, 'w').write(s)
    return out

def parse_pose_atoms(pdbqt_str):
    xyz = []
    for line in pdbqt_str.splitlines():
        if line.startswith(('ATOM', 'HETATM')):
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(xyz)

lig = ligand_pdbqt()
rows = []
fig, axes = plt.subplots(2, 5, figsize=(22, 9), subplot_kw={'projection': '3d'})
t0 = time.time()
for i, (gene, pid, paper_aff) in enumerate(TARGETS):
    path = fetch_pdb(pid)
    prot, het, title = clean_pdb(path)
    print(gene, pid, title[:70], flush=True)
    ca = [l for l in prot if l[12:16].strip() == 'CA']
    # box center: largest non-cofactor hetero ligand residue (CB-Dock2 cavity-like)
    COF = {'FAD', 'NAD', 'NAP', 'NDP', 'HEM', 'ATP', 'ADP', 'AMP', 'GNP', 'GTP', 'GDP', 'SAM', 'SAH', 'COA', 'ACO', 'FMN', 'PLP', 'BTN'}
    groups = {}
    for l in het:
        key = (l[17:20].strip(), l[21], l[22:26])
        groups.setdefault(key, []).append(l)
    lig_groups = [v for k, v in groups.items() if k[0] not in COF]
    if lig_groups:
        center = centroid(max(lig_groups, key=len))
    elif het:
        center = centroid(het)
    else:
        center = centroid(ca)
    rec = receptor_pdbqt(prot, f'{RES}/dock/{gene}_{pid}.pdbqt')
    v = Vina(sf_name='vina', cpu=2, seed=42, verbosity=0)
    v.set_receptor(rec)
    v.set_ligand_from_file(lig)
    v.compute_vina_maps(center=list(center), box_size=[25, 25, 25])
    v.dock(exhaustiveness=8, n_poses=5)
    aff = v.energies(n_poses=1)[0][0]
    pose = parse_pose_atoms(v.poses(n_poses=1))
    rc, rm = _coords(rec)
    from scipy.spatial import cKDTree
    _hits = cKDTree(rc).query_ball_point(pose, 4.5) if len(rc) else []
    contacts = sorted({f'{rm[i][2]}{rm[i][1]}{rm[i][0]}' for hh in _hits for i in hh if rm[i][2] in AA3})
    rows.append({'gene': gene, 'pdb': pid.upper(), 'vina_affinity_kcal_mol': float(aff),
                 'paper_affinity': paper_aff, 'box_center': [float(v) for v in np.round(center, 1)],
                 'contact_residues': ';'.join(contacts)})
    print(gene, 'affinity', aff, 'paper', paper_aff, f'{time.time()-t0:.0f}s', flush=True)
    # complex pdb
    with open(f'{RES}/dock/{gene}_{pid}_complex.pdb', 'w') as fh:
        fh.write(''.join(prot))
        for j, (x, y, z) in enumerate(pose):
            fh.write(f'HETATM{9000+j:5d}  C   BAP L   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00           C\n')
        fh.write('END\n')
    ax = axes[i // 5, i % 5]
    ca_xyz = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in ca])
    ax.scatter(ca_xyz[:, 0], ca_xyz[:, 1], ca_xyz[:, 2], s=2, c='lightgray', alpha=0.5)
    ax.scatter(pose[:, 0], pose[:, 1], pose[:, 2], s=25, c='red')
    ax.set_title(f'{gene} ({pid.upper()})\nVina {aff:.1f} / paper {paper_aff}', fontsize=9)
    ax.set_axis_off()
pd.DataFrame(rows).to_csv(f'{RES}/docking_scores.csv', index=False)
plt.suptitle('BaP docking — local AutoDock Vina (CB-Dock2 engine equivalent)')
plt.tight_layout(); plt.savefig(f'{FIG}/fig7_docking.png', dpi=150); plt.close()
print('STEP7 DONE', flush=True)