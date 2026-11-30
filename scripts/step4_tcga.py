#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 4: TCGA-ESCA validation (paper Fig4).
risk score = transported logistic signature; surv_cutpoint (maxstat log-rank);
KM + log-rank; Cox HR; 1/3-y timeROC (Uno IPCW) + bootstrap CI; CIBERSORT (nu-SVR, LM22).
Usage: step4_tcga.py [repro|paper12]
"""
import json, sys, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.svm import NuSVR
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings('ignore')
import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"
FIG = f"{RES}/figs"
MODE = sys.argv[1] if len(sys.argv) > 1 else 'repro'
RNG = 42

from config import CFG
PAPER12 = CFG['anchor_core_genes']
if MODE == 'paper12':
    core = PAPER12
else:
    core = json.load(open(f'{RES}/best_model.json'))['core_genes']
tag = MODE
print('mode', MODE, 'genes', core, flush=True)

# ---------- TCGA expression ----------
expr = pd.read_csv(f"{DATA}/{CFG['disease']['tcga_expr']}", sep='\t', index_col=0)  # genes x samples, log2
expr = expr.T  # samples x genes
surv = pd.read_csv(f"{DATA}/{CFG['disease']['tcga_surv']}", sep='\t')
surv = surv[['sample', 'OS', 'OS.time']].dropna()
surv = surv[surv['OS.time'] > 0]
common_s = [s for s in surv['sample'] if s in expr.index]
surv = surv.set_index('sample').loc[common_s]
E = expr.loc[common_s]
print('TCGA samples with OS:', len(E), flush=True)

# ---------- risk score (transported logistic) ----------
merged = pd.read_pickle(f'{RES}/merged_corrected.pkl')
ms = json.load(open(f'{RES}/merged_samples.json'))
ytr = np.array([1 if g == 'tumor' else 0 for g in ms['group']])
okg = [g for g in core if g in merged.columns and g in E.columns]
Xtr = merged[okg].values
sc_tr = StandardScaler().fit(Xtr)
lr = LogisticRegression(C=1.0, max_iter=5000).fit(sc_tr.transform(Xtr), ytr)
Xtc = E[okg].values
sc_tc = StandardScaler().fit(Xtc)
risk = lr.decision_function(sc_tc.transform(Xtc))
risk = (risk - risk.mean()) / risk.std()

# ---------- surv_cutpoint (maxstat) ----------
best_cut, best_stat = None, -1
for q in np.arange(0.25, 0.76, 0.01):
    cut = np.quantile(risk, q)
    hi = risk > cut
    if hi.sum() < 10 or (~hi).sum() < 10: continue
    r = logrank_test(surv['OS.time'][hi], surv['OS.time'][~hi], surv['OS'][hi], surv['OS'][~hi])
    s = abs(r.test_statistic)
    if s > best_stat: best_stat, best_cut = s, cut
hi = risk > best_cut
json.dump({'cutpoint': float(best_cut), 'n_high': int(hi.sum()), 'n_low': int((~hi).sum())},
          open(f'{RES}/tcga_cutpoint_{tag}.json', 'w'))

# ---------- KM ----------
kmf = KaplanMeierFitter()
plt.figure(figsize=(7, 6))
for label, mask, c in [('High risk', hi, 'red'), ('Low risk', ~hi, 'blue')]:
    kmf.fit(surv['OS.time'][mask] / 365.25, surv['OS'][mask], label=label)
    kmf.plot_survival_function(ci_show=True, color=c)
lr_res = logrank_test(surv['OS.time'][hi], surv['OS.time'][~hi], surv['OS'][hi], surv['OS'][~hi])
plt.title(f'TCGA-ESCA OS (cutpoint, log-rank P={lr_res.p_value:.2g})')
plt.xlabel('Years'); plt.ylabel('Overall survival')
plt.tight_layout(); plt.savefig(f'{FIG}/fig4A_km_{tag}.png', dpi=150); plt.close()

# ---------- Cox ----------
cox_df = pd.DataFrame({'T': surv['OS.time'].values / 365.25, 'E': surv['OS'].values,
                       'risk': risk, 'group': hi.astype(int)})
cph = CoxPHFitter().fit(cox_df[['T', 'E', 'risk']], 'T', 'E')
hr_cont = np.exp(cph.params_['risk']); ci_cont = np.exp(cph.confidence_intervals_.loc['risk'].values)
cph2 = CoxPHFitter().fit(cox_df[['T', 'E', 'group']], 'T', 'E')
hr_grp = np.exp(cph2.params_['group']); ci_grp = np.exp(cph2.confidence_intervals_.loc['group'].values)
pd.DataFrame([{'model': 'risk_per_SD', 'HR': hr_cont, 'CI_lo': ci_cont[0], 'CI_hi': ci_cont[1], 'p': cph.summary.loc['risk', 'p']},
              {'model': 'high_vs_low', 'HR': hr_grp, 'CI_lo': ci_grp[0], 'CI_hi': ci_grp[1], 'p': cph2.summary.loc['group', 'p']}
              ]).to_csv(f'{RES}/tcga_cox_{tag}.csv', index=False)
print('Cox HR high/low', hr_grp, ci_grp, 'p', cph2.summary.loc['group', 'p'], flush=True)

# ---------- risk variant: TCGA-fitted Lasso-Cox weights (paper risk construction unspecified) ----------
Ztc = (E[okg] - E[okg].mean()) / E[okg].std()
dfc = pd.DataFrame(Ztc.values, columns=okg)
dfc['T'] = surv['OS.time'].values / 365.25; dfc['E'] = surv['OS'].values
c1 = CoxPHFitter(penalizer=0.01, l1_ratio=1.0).fit(dfc, 'T', 'E')
risk2 = Ztc.values @ c1.params_.values
risk2 = (risk2 - risk2.mean()) / risk2.std()
best2, cut2 = -1, None
for q in np.arange(0.25, 0.76, 0.01):
    c = np.quantile(risk2, q); h = risk2 > c
    if h.sum() < 10 or (~h).sum() < 10: continue
    r = logrank_test(surv['OS.time'][h], surv['OS.time'][~h], surv['OS'][h], surv['OS'][~h])
    if abs(r.test_statistic) > best2: best2, cut2 = abs(r.test_statistic), c
h2 = risk2 > cut2
d2 = pd.DataFrame({'T': surv['OS.time'].values / 365.25, 'E': surv['OS'].values, 'g': h2.astype(int)})
c2 = CoxPHFitter().fit(d2, 'T', 'E')
hr2 = float(np.exp(c2.params_['g'])); ci2 = np.exp(c2.confidence_intervals_.loc['g'].values)
pd.DataFrame([{'model': 'lassocox_high_vs_low', 'HR': hr2, 'CI_lo': ci2[0], 'CI_hi': ci2[1],
               'p': float(c2.summary.loc['g', 'p'])}]).to_csv(f'{RES}/tcga_cox_{tag}_lassocox.csv', index=False)
kmf = KaplanMeierFitter()
plt.figure(figsize=(7, 6))
for label, mask, c in [('High risk', h2, 'red'), ('Low risk', ~h2, 'blue')]:
    kmf.fit(surv['OS.time'][mask] / 365.25, surv['OS'][mask], label=label)
    kmf.plot_survival_function(ci_show=True, color=c)
plt.title(f'TCGA-ESCA OS — Lasso-Cox risk (HR={hr2:.2f}, P={c2.summary.loc["g", "p"]:.2g})')
plt.xlabel('Years'); plt.ylabel('Overall survival')
plt.tight_layout(); plt.savefig(f'{FIG}/fig4A_km_{tag}_lassocox.png', dpi=150); plt.close()
print('Lasso-Cox variant HR', hr2, ci2, 'p', c2.summary.loc['g', 'p'], flush=True)

# ---------- timeROC (Uno IPCW) ----------
T = surv['OS.time'].values / 365.25; Ev = surv['OS'].values
# KM of censoring
cens_km = KaplanMeierFitter().fit(T, 1 - Ev)
def G(t):
    return float(cens_km.survival_function_at_times(t).iloc[0])
def time_auc(t, score, T, Ev):
    cases = (T <= t) & (Ev == 1); controls = T > t
    if cases.sum() == 0 or controls.sum() == 0: return np.nan
    wc = np.array([1 / max(G(T[i]), 1e-6) for i in np.where(cases)[0]])
    sc_c = score[cases]; sc_o = score[controls]
    num = 0.0
    for w, s in zip(wc, sc_c):
        num += w * np.sum(s > sc_o) + 0.5 * w * np.sum(s == sc_o)
    den = wc.sum() * controls.sum()
    return num / den
res_roc = {}
rng = np.random.RandomState(RNG)
for t, name in [(1, '1y'), (3, '3y')]:
    a = time_auc(t, risk, T, Ev)
    boots = []
    for _ in range(200):
        idx = rng.randint(0, len(T), len(T))
        bb = time_auc(t, risk[idx], T[idx], Ev[idx])
        if np.isfinite(bb): boots.append(bb)
    ci = np.percentile(boots, [2.5, 97.5])
    res_roc[name] = {'AUC': float(a), 'CI95': [float(ci[0]), float(ci[1])]}
    print(name, a, ci, flush=True)
json.dump(res_roc, open(f'{RES}/tcga_timeroc_{tag}.json', 'w'), indent=1)

plt.figure(figsize=(6, 6))
for name, c in [('1y', 'red'), ('3y', 'blue')]:
    # ROC-like curve across thresholds at fixed time via case/control scores
    t = 1 if name == '1y' else 3
    cases = (T <= t) & (Ev == 1); controls = T > t
    ths = np.quantile(risk, np.linspace(0.01, 0.99, 99))
    tpr = [np.mean(risk[cases] > th) for th in ths]
    fpr = [np.mean(risk[controls] > th) for th in ths]
    plt.plot(fpr, tpr, color=c, lw=2, label=f'{name} AUC={res_roc[name]["AUC"]:.3f}')
plt.plot([0, 1], [0, 1], 'k--')
plt.xlabel('1 - Specificity'); plt.ylabel('Sensitivity'); plt.legend(); plt.title('Time-dependent ROC (TCGA)')
plt.tight_layout(); plt.savefig(f'{FIG}/fig4B_timeroc_{tag}.png', dpi=150); plt.close()

# ---------- CIBERSORT nu-SVR ----------
lm22 = pd.read_csv(f'{DATA}/LM22.txt', sep='\t', index_col=0)
mix = (2 ** E) - 1
genes_i = [g for g in lm22.index if g in mix.columns]
LM = lm22.loc[genes_i].values
M = mix[genes_i].values
# e1071::svm scales by default; sklearn does not -> scale X and y per fit (100x faster, well-conditioned QP)
from sklearn.preprocessing import StandardScaler as _SS
sx = _SS().fit(LM)
LMs = sx.transform(LM)
fracs = []
for i in range(M.shape[0]):
    sy = _SS().fit(M[i].reshape(-1, 1))
    ys = sy.transform(M[i].reshape(-1, 1)).ravel()
    svr = NuSVR(nu=0.5, kernel='linear', C=1.0).fit(LMs, ys)
    w = (svr.dual_coef_ @ svr.support_vectors_).ravel()
    w = w * sy.scale_[0] / sx.scale_
    w = np.clip(w, 0, None)
    w = w / w.sum() if w.sum() > 0 else w
    fracs.append(w)
F = pd.DataFrame(fracs, index=E.index, columns=lm22.columns)
F.to_csv(f'{RES}/cibersort_fractions.csv')
# immune heatmap by risk group + correlation
corr = F.apply(lambda c: stats.spearmanr(risk, c)[0])
pd.DataFrame({'cell': F.columns, 'spearman_r': corr}).to_csv(f'{RES}/immune_corr_{tag}.csv', index=False)
Z = (F - F.mean()) / F.std()
order = np.argsort(risk)
plt.figure(figsize=(12, 7))
sns.heatmap(Z.iloc[order].T, cmap='RdBu_r', center=0, xticklabels=False,
            cbar_kws={'label': 'z-score'})
plt.title('CIBERSORT LM22 fractions — samples ordered by risk score')
plt.tight_layout(); plt.savefig(f'{FIG}/fig4C_immune_heatmap_{tag}.png', dpi=150); plt.close()
# boxplots top |corr| cells
top = corr.abs().sort_values(ascending=False).index[:6]
plt.figure(figsize=(12, 5))
for i, c in enumerate(top):
    plt.subplot(2, 3, i + 1)
    plt.boxplot([F.loc[hi, c], F.loc[~hi, c]], tick_labels=['High', 'Low'])
    plt.title(f'{c}\nr={corr[c]:.2f}', fontsize=9)
plt.tight_layout(); plt.savefig(f'{FIG}/fig4D_immune_box_{tag}.png', dpi=150); plt.close()
pd.DataFrame({'sample': E.index, 'risk': risk, 'group': hi.astype(int)}).to_csv(f'{RES}/tcga_risk_{tag}.csv', index=False)
print('STEP4 DONE', MODE, flush=True)