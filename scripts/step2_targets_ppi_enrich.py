#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 2: 3-db target union, DEG intersection, Venn,
STRING PPI (score>0.4) + hub degrees, GO/KEGG enrichment."""
import json, os, itertools, io
import numpy as np
import pandas as pd
import requests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"

chembl = set(json.load(open(f'{DATA}/chembl_human_targets.json')).values())
swiss = set(x.strip() for x in open(f'{RES}/swiss_genes.txt') if x.strip())
pm_path = f'{RES}/pharmmapper_genes.txt'
pharm = set(x.strip() for x in open(pm_path) if x.strip()) if os.path.exists(pm_path) else set()
print('ChEMBL:', len(chembl), 'Swiss:', len(swiss), 'PharmMapper:', len(pharm))

sets = {'ChEMBL': chembl, 'Swiss': swiss, 'PharmMapper': pharm}
union = set().union(*sets.values())
open(f'{RES}/bap_targets_union.txt', 'w').write('\n'.join(sorted(union)))
json.dump({k: sorted(v) for k, v in sets.items()}, open(f'{RES}/bap_targets_by_db.json', 'w'), indent=1)
print('union:', len(union), '(paper 479)')

deg = pd.read_csv(f'{RES}/deg_significant.csv')
degs = set(deg.gene)
cand = sorted(union & degs)
pd.DataFrame({'gene': cand}).to_csv(f'{RES}/candidates_82.csv', index=False)
print('candidates:', len(cand), '(paper 82)')
print(cand)

# ---- Venn fig1B (3 db) ----
def venn3(ax, sets, labels, colors, title):
    names = list(sets)
    A, B, C = [sets[n] for n in names]
    only = [len(A - B - C), len(B - A - C), len(C - A - B)]
    ab = len((A & B) - C); ac = len((A & C) - B); bc = len((B & C) - A)
    abc = len(A & B & C)
    pos = [(0.35, 0.62), (0.65, 0.62), (0.5, 0.32)]
    for p, c, lab in zip(pos, colors, labels):
        ax.add_patch(Circle(p, 0.28, color=c, alpha=0.55))
    txt = [(0.28, 0.72, only[0]), (0.72, 0.72, only[1]), (0.5, 0.18, only[2]),
           (0.5, 0.72, ab), (0.36, 0.42, ac), (0.64, 0.42, bc), (0.5, 0.52, abc)]
    tot = len(A | B | C)
    for x, y, v in txt:
        ax.text(x, y, f'{v}\n({v/tot*100:.1f}%)', ha='center', va='center', fontsize=8)
    for p, lab, c in zip([(0.2, 0.95), (0.8, 0.95), (0.5, 0.02)], labels, colors):
        ax.text(p[0], p[1], lab, ha='center', color=c, fontsize=10, weight='bold')
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
    ax.set_title(f'{title}\nUnion Gene Count: {tot}')

fig, ax = plt.subplots(figsize=(6, 6))
venn3(ax, sets, ['ChEMBL gene', 'Swiss gene', 'Pharmmapper gene'], ['#f4a582', '#92c5de', '#a6dba0'], 'BaP target prediction')
plt.tight_layout(); plt.savefig(f'{RES}/figs/fig1B_venn_targets.png', dpi=150); plt.close()

# ---- Venn fig2E (BaP vs DEG) ----
fig, ax = plt.subplots(figsize=(6, 4.5))
b_only = len(union - degs); d_only = len(degs - union); inter = len(cand)
tot = len(union | degs)
ax.add_patch(Circle((0.38, 0.5), 0.3, color='#9e9ac8', alpha=.7))
ax.add_patch(Circle((0.62, 0.5), 0.3, color='#fde0dd', alpha=.9))
ax.text(0.25, 0.5, f'{b_only}\n({b_only/tot*100:.1f}%)', ha='center', fontsize=9)
ax.text(0.75, 0.5, f'{d_only}\n({d_only/tot*100:.1f}%)', ha='center', fontsize=9)
ax.text(0.5, 0.5, f'{inter}\n({inter/tot*100:.1f}%)', ha='center', fontsize=9)
ax.text(0.3, 0.85, 'Benzo[a]pyrene', ha='center', fontsize=10)
ax.text(0.7, 0.85, 'DEG', ha='center', fontsize=10)
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis('off')
plt.tight_layout(); plt.savefig(f'{RES}/figs/fig2E_venn_intersect.png', dpi=150); plt.close()

# ---- STRING PPI ----
if cand:
    r = requests.get('https://string-db.org/api/tsv/network',
                     params={'identifiers': '\r'.join(cand), 'species': 9606, 'required_score': 400},
                     timeout=120)
    edges = pd.read_csv(io.StringIO(r.text), sep='\t') if r.status_code == 200 else pd.DataFrame()
    if len(edges):
        edges.to_csv(f'{RES}/ppi_edges.csv', index=False)
        degs_ppi = {}
        for _, e in edges.iterrows():
            degs_ppi[e.preferredName_A] = degs_ppi.get(e.preferredName_A, 0) + 1
            degs_ppi[e.preferredName_B] = degs_ppi.get(e.preferredName_B, 0) + 1
        hubs = sorted(degs_ppi.items(), key=lambda x: -x[1])
        json.dump(hubs, open(f'{RES}/ppi_hubs.json', 'w'), indent=1)
        print('PPI edges:', len(edges), 'top hubs:', hubs[:10])
        # circular network
        nodes = sorted(degs_ppi)
        ang = np.linspace(0, 2 * np.pi, len(nodes), endpoint=False)
        xy = {n: (np.cos(a), np.sin(a)) for n, a in zip(nodes, ang)}
        fig, ax = plt.subplots(figsize=(9, 9))
        for _, e in edges.iterrows():
            a, b = xy[e.preferredName_A], xy[e.preferredName_B]
            ax.plot([a[0], b[0]], [a[1], b[1]], c='grey', lw=.3, alpha=.5)
        for n in nodes:
            x, y = xy[n]
            ax.scatter(x, y, s=120, c='#e41a1c' if degs_ppi[n] >= np.median(list(degs_ppi.values())) else '#377eb8', zorder=3)
            ax.text(x * 1.12, y * 1.12, n, fontsize=6, ha='center', va='center')
        ax.axis('off'); ax.set_title('PPI network (STRING score>0.4)')
        plt.tight_layout(); plt.savefig(f'{RES}/figs/fig2F_ppi.png', dpi=150); plt.close()

# ---- GO / KEGG enrichment ----
import gseapy as gp
try:
    enr = gp.enrichr(gene_list=cand,
                     gene_sets=['GO_Biological_Process_2021', 'GO_Cellular_Component_2021',
                                'GO_Molecular_Function_2021', 'KEGG_2021_Human'],
                     organism='human', outdir=None, cutoff=0.05)
    res = enr.results
    res.to_csv(f'{RES}/enrichment_go_kegg.csv', index=False)
    print('enrichment terms:', len(res))
    for lib, fname in [('GO_Biological_Process_2021', 'fig2G_go_bp.png'),
                       ('GO_Cellular_Component_2021', 'fig2G_go_cc.png'),
                       ('GO_Molecular_Function_2021', 'fig2G_go_mf.png'),
                       ('KEGG_2021_Human', 'fig2H_kegg.png')]:
        sub = res[res.Gene_set == lib].sort_values('Adjusted P-value').head(12)
        if not len(sub):
            continue
        fig, ax = plt.subplots(figsize=(8, 5))
        ax.barh(range(len(sub))[::-1], sub['Combined Score'], color='#d6604d')
        ax.set_yticks(range(len(sub))[::-1]); ax.set_yticklabels(sub.Term, fontsize=7)
        ax.set_xlabel('Combined Score'); ax.set_title(lib)
        plt.tight_layout(); plt.savefig(f'{RES}/figs/{fname}', dpi=150); plt.close()
except Exception as e:
    print('enrichr failed:', e)
print('STEP2 DONE')