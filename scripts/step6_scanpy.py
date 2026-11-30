#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 6: single-cell (GSE196756, paper Fig6).
scanpy port of Seurat workflow: QC -> normalize -> HVG -> PCA -> neighbors -> UMAP -> leiden;
marker-based annotation (9 types, replaces SingleR); model score = sc.tl.score_genes(12 signature).
"""
import json, os, glob, tarfile, warnings
import numpy as np
import pandas as pd
import scanpy as sc
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"
FIG = f"{RES}/figs"
sc.settings.verbosity = 1
sc.settings.n_jobs = 2

CORE = json.load(open(f'{RES}/best_model.json'))['core_genes']
from config import CFG
PAPER12 = CFG['anchor_core_genes']
MODE = os.environ.get('SC_MODE', 'repro')
sig = CORE if MODE == 'repro' else PAPER12

# ---------- extract ----------
scdir = f'{DATA}/sc'
os.makedirs(scdir, exist_ok=True)
tar = os.environ.get('SC_TAR', f"{DATA}/{CFG['disease']['singlecell_tar']}")
if os.environ.get('SC_PARTIAL') == '1':
    # extract only fully-downloaded members from a truncated tar prefix
    S = os.path.getsize(tar)
    off = 0
    with open(tar, 'rb') as f:
        while True:
            f.seek(off)
            hdr = f.read(512)
            if len(hdr) < 512 or hdr[:100].strip(b'\0') == b'': break
            name = hdr[0:100].split(b'\0')[0].decode()
            try: size = int(hdr[124:136].split(b'\0')[0].decode() or '0', 8)
            except Exception: break
            typ = hdr[156:157]
            if typ in (b'0', b'\0', b'7'):
                end = off + 512 + ((size + 511) // 512) * 512
                if end > S: break
                f.seek(off + 512)
                data = f.read(size)
                dst = os.path.join(scdir, name)
                os.makedirs(os.path.dirname(dst), exist_ok=True)
                with open(dst, 'wb') as out:
                    out.write(data)
                off = end
            else:
                off += 512
    names = [n for n in os.listdir(scdir)]
else:
    with tarfile.open(tar) as tf:
        names = tf.getnames()
        tf.extractall(scdir)
print('tar members:', len(names), names[:8], flush=True)

adatas = []
h5s = sorted(glob.glob(f'{scdir}/**/*.h5', recursive=True))
mtx_dirs = sorted({os.path.dirname(p) for p in glob.glob(f'{scdir}/**/matrix.mtx*', recursive=True)})
geo_mtx = sorted(glob.glob(f'{scdir}/**/*_matrix.mtx*', recursive=True))
_excl = [x for x in os.environ.get('SC_EXCLUDE', ','.join(CFG['singlecell'].get('exclude', []))).split(',') if x]
geo_mtx = [p for p in geo_mtx if not any(x in os.path.basename(p) for x in _excl)]
h5s = [p for p in h5s if not any(x in os.path.basename(p) for x in _excl)]
csvs = sorted(glob.glob(f'{scdir}/**/*count*.csv*', recursive=True) + glob.glob(f'{scdir}/**/*matrix*.csv*', recursive=True))
print('h5:', len(h5s), 'mtx:', len(mtx_dirs), 'geo_mtx:', len(geo_mtx), 'csv:', len(csvs), flush=True)
if geo_mtx:
    from scipy.io import mmread
    import gzip as _gz
    for p in geo_mtx:
        pre = p.replace('_matrix.mtx.gz', '').replace('_matrix.mtx', '')
        try:
            feat = pd.read_csv(pre + '_features.tsv.gz', sep='\t', header=None)
            bc = pd.read_csv(pre + '_barcodes.tsv.gz', sep='\t', header=None)
            with _gz.open(p, 'rb') as fh:
                mat = mmread(fh).T.tocsr()
        except Exception as e:
            print('SKIP corrupt sample', os.path.basename(pre), str(e)[:60], flush=True)
            continue
        a = sc.AnnData(mat.astype('float32'))
        a.var_names = feat[1].astype(str).values if feat.shape[1] > 1 else feat[0].astype(str).values
        a.obs_names = bc[0].astype(str).values
        a.var_names_make_unique()
        a.obs['sample'] = os.path.basename(pre)
        adatas.append(a)
elif h5s:
    for p in h5s:
        a = sc.read_10x_h5(p)
        a.var_names_make_unique()
        a.obs['sample'] = os.path.basename(p).split('_')[0]
        adatas.append(a)
elif mtx_dirs:
    for d in mtx_dirs:
        a = sc.read_10x_mtx(d, var_names='gene_symbols', cache=False)
        a.var_names_make_unique()
        a.obs['sample'] = os.path.basename(d).split('_')[0]
        adatas.append(a)
elif csvs:
    for p in csvs:
        df = pd.read_csv(p, index_col=0)
        a = sc.AnnData(df.T.values.astype('float32'))
        a.var_names = df.index.astype(str); a.obs_names = df.columns.astype(str)
        a.var_names_make_unique()
        a.obs['sample'] = os.path.basename(p).split('_')[0]
        adatas.append(a)
else:
    raise SystemExit('no recognizable sc matrix in tar')
import anndata as _ad
adata = _ad.concat(adatas, join='inner', index_unique='-') if len(adatas) > 1 else adatas[0]
print('raw cells:', adata.n_obs, flush=True)

# ---------- QC ----------
adata.var['mt'] = adata.var_names.str.startswith(('MT-', 'mt-'))
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], inplace=True, percent_top=None)
adata = adata[(adata.obs.n_genes_by_counts > 200) & (adata.obs.n_genes_by_counts < 6000) & (adata.obs.pct_counts_mt < 20)].copy()
sc.pp.filter_genes(adata, min_cells=3)
print('after QC cells:', adata.n_obs, flush=True)
if CFG['singlecell'].get('doublet'):
    try:
        sc.external.pp.scrublet(adata, batch_key='sample')
        adata = adata[~adata.obs['predicted_doublet']].copy()
        print('after doublet removal:', adata.n_obs, flush=True)
    except Exception as e:
        print('scrublet skipped:', e, flush=True)
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=2000, batch_key='sample')
adata.raw = adata
adata = adata[:, adata.var.highly_variable].copy()  # subset before scale to fit RAM
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=30, svd_solver='arpack')
_rep = 'X_pca'
if CFG['singlecell'].get('integrate'):
    try:
        import harmonypy as hm
        ho = hm.run_harmony(adata.obsm['X_pca'], adata.obs, 'sample')
        adata.obsm['X_pca_harmony'] = ho.Z_corr.T
        _rep = 'X_pca_harmony'
        print('harmony integration applied', flush=True)
    except Exception as e:
        print('harmony skipped:', e, flush=True)
sc.pp.neighbors(adata, n_neighbors=15, n_pcs=20, use_rep=_rep)
sc.tl.umap(adata)
sc.tl.leiden(adata, resolution=CFG['singlecell'].get('leiden_res', 0.6), key_added='leiden')

# ---------- marker annotation ----------
MARK = CFG['markers']
avail = adata.raw.var_names if adata.raw is not None else adata.var_names
expr = pd.DataFrame(adata.raw[:, [g for g in sum(MARK.values(), []) if g in avail]].X.toarray() if hasattr(adata.raw[:, [g for g in sum(MARK.values(), []) if g in avail]].X, 'toarray') else adata.raw[:, [g for g in sum(MARK.values(), []) if g in avail]].X,
                    index=adata.obs_names, columns=[g for g in sum(MARK.values(), []) if g in avail])
cl_mean = expr.groupby(adata.obs['leiden']).mean()
annot = {}
for cl in cl_mean.index:
    scores = {}
    for ct, gs in MARK.items():
        gg = [g for g in gs if g in cl_mean.columns]
        scores[ct] = cl_mean.loc[cl, gg].mean() if gg else -1
    annot[cl] = max(scores, key=scores.get)
adata.obs['celltype'] = adata.obs['leiden'].map(annot)
print(adata.obs['celltype'].value_counts(), flush=True)

# ---------- model score ----------
sig_ok = [g for g in sig if g in adata.raw.var_names]
sc.tl.score_genes(adata, sig_ok, score_name='model_score', use_raw=True)
cluster_score = adata.obs.groupby('celltype')['model_score'].mean().sort_values(ascending=False)
cluster_score.to_csv(f'{RES}/sc_cluster_score_{MODE}.csv')
pd.DataFrame({'leiden': list(annot.keys()), 'celltype': list(annot.values())}).to_csv(f'{RES}/sc_annotation_{MODE}.csv', index=False)
print(cluster_score, flush=True)

# ---------- figures ----------
sc.pl.umap(adata, color=['celltype'], legend_loc='on data', show=False, frameon=False, title='Cell types (GSE196756)')
plt.tight_layout(); plt.savefig(f'{FIG}/fig6A_umap_{MODE}.png', dpi=150); plt.close('all')
sc.pl.umap(adata, color=['model_score'], show=False, frameon=False, cmap='viridis', title='Signature model score')
plt.tight_layout(); plt.savefig(f'{FIG}/fig6B_score_umap_{MODE}.png', dpi=150); plt.close('all')
sc.pl.violin(adata, keys='model_score', groupby='celltype', rotation=45, show=False)
plt.tight_layout(); plt.savefig(f'{FIG}/fig6C_violin_{MODE}.png', dpi=150); plt.close('all')
mk = [g for g in sum(MARK.values(), []) if g in adata.raw.var_names]
sc.pl.dotplot(adata, var_names=mk[:24], groupby='celltype', use_raw=True, show=False, standard_scale='var')
plt.tight_layout(); plt.savefig(f'{FIG}/fig6D_dotplot_{MODE}.png', dpi=150); plt.close('all')
adata.obs[['sample', 'leiden', 'celltype', 'model_score']].to_csv(f'{RES}/sc_obs_{MODE}.csv')
print('STEP6 DONE', MODE, adata.n_obs, flush=True)