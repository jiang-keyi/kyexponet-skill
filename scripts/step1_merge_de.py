#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 1: probe annotation, merge 3 discovery GEO sets,
SVA-like + ComBat batch correction, QC (PCA/ADONIS/silhouette), limma-style DE.
Faithful Python port of the paper's R workflow (limma + sva::ComBat + vegan::adonis)."""
import json, re, sys
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import digamma, polygamma
from sklearn.decomposition import PCA
from sklearn.metrics import silhouette_score
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"
import os
os.makedirs(f"{RES}/figs", exist_ok=True)

# ---------- 1. probe -> gene symbol ----------
def load_platform_map(path, symbol_col, control_col=None):
    mp = {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        in_tab = False
        header = None
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('!platform_table_begin'):
                in_tab = True; continue
            if line.startswith('!platform_table_end'):
                break
            if not in_tab:
                continue
            parts = line.split('\t')
            if header is None:
                header = parts; continue
            d = dict(zip(header, parts))
            if control_col and d.get(control_col, '0') not in ('0', '', 'False'):
                continue
            sym = d.get(symbol_col, '').strip()
            if not sym:
                continue
            sym = sym.split(' /// ')[0].strip()
            if sym and sym not in ('---', 'NA'):
                mp[d['ID']] = sym
    return mp

_SYM = {'GPL20115': ('GeneSymbol', 'ControlType')}
MAPS = {}
for _pl in sorted(set(DISC.values())):
    _sc, _cc = _SYM.get(_pl, ('Gene Symbol', None))
    _p = f'{DATA}/{_pl}_table.txt'
    if os.path.exists(_p):
        MAPS[_pl] = load_platform_map(_p, _sc, _cc)
print('platform map sizes:', {k: len(v) for k, v in MAPS.items()})

def gene_level(ds, platform):
    df = pd.read_pickle(f'{RES}/{ds}_expr.pkl')
    mp = MAPS[platform]
    df = df[df.index.isin(mp)]
    sym = pd.Series([mp[i] for i in df.index], index=df.index)
    # collapse duplicate probes: keep probe with highest mean expression
    order = df.mean(axis=1).sort_values(ascending=False).index
    df = df.loc[order]
    df.index = sym.loc[order]
    df = df[~df.index.duplicated(keep='first')]
    # log2 if linear scale
    if np.nanmedian(df.values) > 30:
        df = np.log2(df.clip(lower=0) + 1)
    return df

from config import CFG
DISC = CFG['disease']['discovery_geo']
mats, groups, batches = [], [], []
for ds, pl in DISC.items():
    g = gene_level(ds, pl)
    samp = json.load(open(f'{RES}/{ds}_samples.json'))
    mats.append(g)
    groups += samp['groups']
    batches += [ds] * g.shape[1]
    print(ds, 'genes:', g.shape[0])

common = sorted(set.intersection(*[set(m.index) for m in mats]))
print('common genes:', len(common))
Y = pd.concat([m.loc[common] for m in mats], axis=1).T  # samples x genes
groups = np.array(groups)
batches = np.array(batches)
tumor = (groups == 'tumor').astype(int)
print('merged:', Y.shape, 'tumor:', tumor.sum(), 'normal:', (1 - tumor).sum())

# ---------- 2. QC metrics ----------
def qc_metrics(Ymat, batch, tumor):
    Z = (Ymat - Ymat.mean(0)) / (Ymat.std(0) + 1e-9)
    pca = PCA(n_components=10).fit(Z)
    ev = pca.explained_variance_ratio_[:2] * 100
    pcs = pca.transform(Z)[:, :50]
    sil = silhouette_score(pcs, batch)
    # ADONIS (PERMANOVA, Euclidean, 999 permutations) on z-scored expression
    D2 = ((Z[:, None, :] - Z[None, :, :]) ** 2).sum(-1) if Z.shape[0] <= 200 else None
    n = Z.shape[0]
    if D2 is None:
        from scipy.spatial.distance import pdist, squareform
        D2 = squareform(pdist(Z, 'sqeuclidean'))
    ss_tot = D2.sum() / (2 * n)
    idx = np.arange(n)
    def ss_between(lab):
        ss = 0.0
        for g in np.unique(lab):
            ii = idx[lab == g]
            ng = len(ii)
            ss += D2[np.ix_(ii, ii)].sum() / (2 * ng)
        return ss_tot - ss
    ss_b = ss_between(batch)
    r2 = ss_b / ss_tot
    rng = np.random.default_rng(42)
    cnt = 0
    for _ in range(999):
        perm = rng.permutation(batch)
        if ss_between(perm) >= ss_b:
            cnt += 1
    return {'PC1_pct': round(ev[0], 1), 'PC2_pct': round(ev[1], 1),
            'adonis_batch_R2_pct': round(r2 * 100, 1), 'adonis_p': (cnt + 1) / 1000,
            'silhouette_batch': round(sil, 3)}, pcs

before, pcs_before = qc_metrics(Y.values, batches, tumor)
print('BEFORE:', before)

# ---------- 3. ComBat (parametric EB), preserve group effect ----------
from pycombat.pycombat import Combat
X = tumor[:, None].astype(float)
Yc = Combat(mode='p').fit_transform(Y.values, batches, X=X)
Ycorr = pd.DataFrame(Yc, index=Y.index, columns=Y.columns)
after, pcs_after = qc_metrics(Yc, batches, tumor)
print('AFTER:', after)
json.dump({'before': before, 'after': after,
           'paper': {'PC1': [56.0, 23.8], 'PC2': [17.5, 11.7], 'adonis': [79.8, 3.0], 'sil': [0.575, -0.013]}},
          open(f'{RES}/batch_qc_metrics.json', 'w'), indent=1)
Ycorr.to_pickle(f'{RES}/merged_corrected.pkl')
json.dump({'samples': list(Ycorr.index), 'batch': batches.tolist(), 'group': groups.tolist()},
          open(f'{RES}/merged_samples.json', 'w'))

# ---------- 4. limma-style moderated t (eBayes) ----------
def fit_f_dist(s2, df1):
    z = np.log(s2)
    e = z - digamma(df1 / 2) + np.log(df1 / 2)
    emean = e.mean()
    evar = np.sum((e - emean) ** 2) / (len(e) - 1)
    evar_target = polygamma(1, df1 / 2).mean()
    excess = evar - evar_target
    if excess > 0:
        # trigamma inverse (Newton, limma-style)
        y = excess
        x = 0.5 + 1 / y if y < 1e7 else 1 / np.sqrt(y)
        for _ in range(50):
            t = polygamma(1, x)
            step = t * (1 - t / y) / polygamma(2, x)
            x = x + step
            if np.abs(step) < 1e-8 * x:
                break
        df0 = 2 * x
        s02 = np.exp(emean + digamma(df0 / 2) - np.log(df0 / 2))
    else:
        df0, s02 = np.inf, np.exp(emean)
    return df0, s02

G = Ycorr.values.T  # genes x samples
n, p = G.shape[1], 2
Xd = np.column_stack([np.ones(n), tumor])
beta = np.linalg.solve(Xd.T @ Xd, Xd.T @ G.T).T  # genes x 2
resid = G - beta @ Xd.T
df1 = n - p
s2 = (resid ** 2).sum(1) / df1
df0, s02 = fit_f_dist(s2, df1)
s2_post = (df1 * s2 + df0 * s02) / (df1 + df0)
cov_unscaled = np.sqrt(np.linalg.inv(Xd.T @ Xd)[1, 1])
tmod = beta[:, 1] / (np.sqrt(s2_post) * cov_unscaled)
pval = 2 * stats.t.sf(np.abs(tmod), df1 + df0)
fdr = multipletests(pval, method='fdr_bh')[1]
deg = pd.DataFrame({'gene': Ycorr.columns, 'log2FC': beta[:, 1], 't': tmod, 'P': pval, 'FDR': fdr})
deg.to_csv(f'{RES}/deg_all_genes.csv', index=False)
sig = deg[(deg.FDR < 0.05) & (deg.log2FC.abs() > 0.585)]
sig.to_csv(f'{RES}/deg_significant.csv', index=False)
print('DEGs (FDR<0.05 & |log2FC|>0.585):', len(sig), 'up:', (sig.log2FC > 0).sum(), 'down:', (sig.log2FC < 0).sum(), '(paper: 1729)')

# ---------- 5. figures ----------
fig, axes = plt.subplots(1, 2, figsize=(11, 5))
for ax, pcs, ttl in [(axes[0], pcs_before, 'PCA Before Batch Effect Removal'),
                     (axes[1], pcs_after, 'PCA After Batch Effect Removal')]:
    for b, c in zip(['GSE157804', 'GSE161533', 'GSE20347'], ['#d62728', '#2ca02c', '#1f77b4']):
        m = batches == b
        ax.scatter(pcs[m, 0], pcs[m, 1], s=14, c=c, label=b, alpha=.8)
    ax.set_title(ttl); ax.set_xlabel('PC1'); ax.set_ylabel('PC2'); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(f'{RES}/figs/fig2AB_pca.png', dpi=150); plt.close()

fig, ax = plt.subplots(figsize=(7, 6))
ns = deg[(deg.FDR >= 0.05) | (deg.log2FC.abs() <= 0.585)]
up = sig[sig.log2FC > 0]; dn = sig[sig.log2FC < 0]
ax.scatter(ns.log2FC, -np.log10(ns.FDR.clip(lower=1e-30)), s=4, c='#9ecae1', label='Not significant')
ax.scatter(dn.log2FC, -np.log10(dn.FDR.clip(lower=1e-30)), s=4, c='#377eb8', label='Down regulated')
ax.scatter(up.log2FC, -np.log10(up.FDR.clip(lower=1e-30)), s=4, c='#e41a1c', label='Up regulated')
for _, r in sig.reindex(sig.log2FC.abs().sort_values(ascending=False).index).head(15).iterrows():
    ax.annotate(r.gene, (r.log2FC, -np.log10(max(r.FDR, 1e-30))), fontsize=6)
ax.axvline(0.585, ls='--', c='grey', lw=.7); ax.axvline(-0.585, ls='--', c='grey', lw=.7)
ax.set_xlabel('Log2 Fold Change'); ax.set_ylabel('-Log10 Adjusted P-value'); ax.legend(fontsize=7)
plt.tight_layout(); plt.savefig(f'{RES}/figs/fig2C_volcano.png', dpi=150); plt.close()

top = sig.reindex(sig.log2FC.abs().sort_values(ascending=False).index).head(100).gene
H = Ycorr[top].T
H = (H - H.mean(1).values[:, None]) / (H.std(1).values[:, None] + 1e-9)
order = np.argsort(tumor)
fig, ax = plt.subplots(figsize=(12, 8))
ax.imshow(H.values[:, order], aspect='auto', cmap='RdBu_r', vmin=-3, vmax=3)
ax.set_yticks(range(len(top))); ax.set_yticklabels(top, fontsize=5)
ax.set_xticks([]); ax.set_title(f'DEG heatmap (Control: {(1-tumor).sum()} | Treat: {tumor.sum()})')
plt.tight_layout(); plt.savefig(f'{RES}/figs/fig2D_heatmap.png', dpi=150); plt.close()
print('STEP1 DONE')