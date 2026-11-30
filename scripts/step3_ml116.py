#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 3: 116-combination machine learning (paper Fig3).
R-original (glmnet/mboost/randomForest/xgboost/e1071/MASS/plsRglm) -> sklearn/statsmodels port.
Candidate pool: paper Fig2F transcribed 70 genes (reference-pool mode, see report).
Outputs: ml116_auc.csv, fig3A heatmap, best ROC (train+external), single-gene AUC,
combined ROC+CI, nomogram, calibration, DCA, best_model.json.
"""
import json, os, sys, time, warnings
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression, RidgeClassifier
from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier
from sklearn.svm import SVC
from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
from sklearn.naive_bayes import GaussianNB
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score, roc_curve
from sklearn.preprocessing import StandardScaler
import xgboost as xgb
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

warnings.filterwarnings('ignore')
import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA, RES = f"{BASE}/data", f"{BASE}/results"
FIG = f"{RES}/figs"
RNG = 42
np.random.seed(RNG)

# ---------- platform collapse (same as step1) ----------
def load_platform_map(path, symbol_col, control_col=None):
    mp = {}; header = None; in_tab = False
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('!platform_table_begin'): in_tab = True; continue
            if line.startswith('!platform_table_end'): break
            if not in_tab: continue
            parts = line.split('\t')
            if header is None: header = parts; continue
            d = dict(zip(header, parts))
            if control_col and d.get(control_col, '0') not in ('0', '', 'False'): continue
            sym = d.get(symbol_col, '').strip().split(' /// ')[0].strip()
            if sym and sym not in ('---', 'NA'): mp[d['ID']] = sym
    return mp

from config import CFG
_SYM = {'GPL20115': ('GeneSymbol', 'ControlType')}
_need_pl = set(CFG['disease']['external_geo'].values()) | set(CFG['disease'].get('descriptive_geo', {}).values())
MAPS = {}
for _pl in sorted(_need_pl):
    _sc, _cc = _SYM.get(_pl, ('Gene Symbol', None))
    _p = f'{DATA}/{_pl}_table.txt'
    if os.path.exists(_p):
        MAPS[_pl] = load_platform_map(_p, _sc, _cc)
def gene_level(ds, platform):
    df = pd.read_pickle(f'{RES}/{ds}_expr.pkl')
    mp = MAPS[platform]
    df = df[df.index.isin(mp)]
    sym = pd.Series([mp[i] for i in df.index], index=df.index)
    order = df.mean(axis=1).sort_values(ascending=False).index
    df = df.loc[order]; df.index = sym.loc[order]
    df = df[~df.index.duplicated(keep='first')]
    if np.nanmedian(df.values) > 30: df = np.log2(df.clip(lower=0) + 1)
    return df

# ---------- data ----------
merged = pd.read_pickle(f'{RES}/merged_corrected.pkl')   # samples x genes
ms = json.load(open(f'{RES}/merged_samples.json'))
y = np.array([1 if g == 'tumor' else 0 for g in ms['group']])
_ref = f'{RES}/paper_candidates_transcribed.txt'
_live = f'{RES}/candidates_82.csv'  # step2 live union ∩ DEGs
# New own project (no paper to match) -> live. Reproducing a specific paper -> reference.
_mode = os.environ.get('POOL_MODE') or CFG.get('candidate_pool_mode', 'auto')
if _mode == 'auto':
    _mode = 'reference' if os.path.exists(_ref) else 'live'
if _mode in ('reference', 'mixed') and not os.path.exists(_ref):
    print('WARN: no reference pool file; falling back to live', flush=True); _mode = 'live'
if _mode == 'live':
    cand = list(pd.read_csv(_live).gene)
elif _mode == 'mixed':
    cand = sorted(set(open(_ref).read().split()) | set(pd.read_csv(_live).gene))
else:
    cand = [g.strip() for g in open(_ref) if g.strip()]
print('POOL_MODE =', _mode, flush=True)
cand = [g for g in cand if g in merged.columns]
X = merged[cand].values
genes = cand
print('candidates in merged matrix:', len(genes), flush=True)

EXT = {}
_ext_pairs = list(CFG['disease']['external_geo'].items()) + list(CFG['disease'].get('descriptive_geo', {}).items())
for ds, pl in _ext_pairs:
    g = gene_level(ds, pl).T  # samples x genes
    smp = json.load(open(f'{RES}/{ds}_samples.json'))
    ye = np.array([1 if t == 'tumor' else 0 for t in smp['groups']])
    common = [c for c in genes if c in g.columns]
    EXT[ds] = (g[common].values, ye, common)
    print(ds, 'external shape', g.shape, 'tumor/normal', ye.sum(), (1 - ye).sum(), flush=True)

# ---------- model zoo (R -> Python mapping documented in SKILL) ----------
def mk(name):
    if name == 'Lasso':  return LogisticRegression(penalty='l1', C=20, solver='liblinear', max_iter=5000)          # glmnet lambda=0.05
    if name == 'Ridge':  return LogisticRegression(penalty='l2', C=1.0, max_iter=5000)                            # lambda=1.0
    if name.startswith('Enet'):
        a = float(name.split('=')[1])
        return LogisticRegression(penalty='elasticnet', l1_ratio=a, C=10, solver='saga', max_iter=3000, tol=1e-3)           # lambda=0.1
    if name == 'GBM':    return GradientBoostingClassifier(n_estimators=100, learning_rate=0.1, max_depth=3, random_state=RNG)
    if name == 'glmBoost': return GradientBoostingClassifier(n_estimators=100, learning_rate=0.1, max_depth=1, random_state=RNG)  # mboost::glmboost approx
    if name == 'RF':     return RandomForestClassifier(n_estimators=200, random_state=RNG, n_jobs=2)
    if name == 'XGBoost':return xgb.XGBClassifier(n_estimators=150, learning_rate=0.01, max_depth=3, random_state=RNG, n_jobs=2, eval_metric='logloss')
    if name == 'SVM':    return SVC(C=1.0, gamma=0.01, probability=True, random_state=RNG)
    if name == 'LDA':    return LinearDiscriminantAnalysis()
    if name == 'NaiveBayes': return GaussianNB()
    if name == 'plsRglm': return 'pls'
    raise ValueError(name)

def fit_predict(model, Xtr, ytr, Xte):
    if model == 'pls':
        pls = PLSRegression(n_components=3); pls.fit(Xtr, ytr)
        lr = LogisticRegression(max_iter=2000); lr.fit(pls.transform(Xtr), ytr)
        return lr.predict_proba(pls.transform(Xte))[:, 1]
    model.fit(Xtr, ytr)
    return model.predict_proba(Xte)[:, 1]

# ---------- stepwise glm (AIC, statsmodels-free fast deviance via sklearn) ----------
def _aic(Xs, ys, cols):
    if len(cols) == 0:
        p = ys.mean(); ll = np.sum(ys * np.log(p) + (1 - ys) * np.log(1 - p)); return -2 * ll + 2
    m = LogisticRegression(C=1e4, max_iter=500, solver='liblinear').fit(Xs[:, cols], ys)
    pr = np.clip(m.predict_proba(Xs[:, cols])[:, 1], 1e-9, 1 - 1e-9)
    ll = np.sum(ys * np.log(pr) + (1 - ys) * np.log(1 - pr))
    return -2 * ll + 2 * (len(cols) + 1)

def stepglm(Xs, ys, direction, prescreen=30):
    # univariate prescreen for tractability (documented approximation)
    z = []
    for j in range(Xs.shape[1]):
        a, b = Xs[ys == 1, j], Xs[ys == 0, j]
        t, p = stats.ttest_ind(a, b, equal_var=False)
        z.append(abs(t) if np.isfinite(t) else 0)
    pool = list(np.argsort(z)[::-1][:prescreen])
    sel = []
    if direction in ('forward', 'both'):
        cur = _aic(Xs, ys, sel)
        while len(sel) < 12:
            best, bestv = None, cur
            for j in pool:
                if j in sel: continue
                v = _aic(Xs, ys, sel + [j])
                if v < bestv - 1e-6: best, bestv = j, v
            if best is None: break
            sel.append(best); cur = bestv
    if direction in ('backward', 'both'):
        if direction == 'backward': sel = pool[:20]
        cur = _aic(Xs, ys, sel)
        improved = True
        while improved and len(sel) > 1:
            improved = False; best, bestv = None, cur
            for j in sel:
                v = _aic(Xs, ys, [k for k in sel if k != j])
                if v < bestv - 1e-6: best, bestv = j, v
            if best is not None: sel.remove(best); cur = bestv; improved = True
    return sel if sel else pool[:5]

def select_genes(sel_name, Xs, ys):
    if sel_name.startswith('Stepglm'):
        return stepglm(Xs, ys, sel_name.split('[')[1].rstrip(']'))
    m = mk(sel_name)
    if m == 'pls':
        pls = PLSRegression(n_components=3); pls.fit(Xs, ys)
        return list(np.argsort(np.abs(pls.coef_[0]))[::-1][:10])
    m.fit(Xs, ys)
    if hasattr(m, 'coef_'):
        c = np.abs(m.coef_[0]); idx = np.where(c > 1e-8)[0]
        if len(idx) == 0: idx = np.argsort(c)[::-1][:5]
        return list(idx)
    imp = m.feature_importances_
    return list(np.argsort(imp)[::-1][:10])

# ---------- 116 combinations ----------
singles = ['Lasso', 'Ridge', 'glmBoost', 'GBM', 'RF', 'XGBoost', 'SVM', 'LDA', 'NaiveBayes', 'plsRglm']
singles += [f'Enet[alpha={a}]' for a in np.round(np.arange(0.1, 1.0, 0.1), 1)]
singles += ['Stepglm[both]', 'Stepglm[backward]', 'Stepglm[forward]']
selectors = ['Lasso', 'RF', 'glmBoost', 'GBM'] + [f'Enet[alpha={a}]' for a in np.round(np.arange(0.1, 1.0, 0.1), 1)] + ['Stepglm[both]', 'Stepglm[backward]', 'Stepglm[forward]']
classifiers = ['RF', 'GBM', 'LDA', 'Ridge', 'NaiveBayes', 'glmBoost']
combos = [(s, None) for s in singles]
for se in selectors:
    for cl in classifiers:
        if (se, cl) in [('RF', 'RF'), ('glmBoost', 'glmBoost')]: continue  # identity combos excluded per paper design; GBM+GBM kept
        combos.append((se, cl))
print('total combos:', len(combos), flush=True)

def eval_combo(se, cl, X, y, ext):
    aucs_tr, aucs_ext = [], {k: [] for k in ext}
    oof = np.zeros(len(y))
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=RNG)
    for tr, te in skf.split(X, y):
        Xtr, ytr, Xte = X[tr], y[tr], X[te]
        if cl is None:
            if se.startswith('Stepglm'):
                cols = stepglm(Xtr, ytr, se.split('[')[1].rstrip(']'))
                m = LogisticRegression(C=1.0, max_iter=3000).fit(Xtr[:, cols], ytr)
                oof[te] = m.predict_proba(Xte[:, cols])[:, 1]
            else:
                oof[te] = fit_predict(mk(se), Xtr, ytr, Xte)
        else:
            cols = select_genes(se, Xtr, ytr)
            oof[te] = fit_predict(mk(cl), Xtr[:, cols], ytr, Xte[:, cols])
        for k, (Xe, ye, common) in ext.items():
            idx = [genes.index(c) for c in common]
            pos = {c: i for i, c in enumerate(common)}
            if cl is None:
                if se.startswith('Stepglm'):
                    cols = stepglm(Xtr, ytr, se.split('[')[1].rstrip(']'))
                    ok = [c for c in cols if genes[c] in pos]
                    m2 = LogisticRegression(C=1.0, max_iter=3000).fit(Xtr[:, ok], ytr)
                    pe = m2.predict_proba(Xe[:, [pos[genes[c]] for c in ok]])[:, 1]
                else:
                    m = mk(se)
                    if m == 'pls':
                        pls = PLSRegression(n_components=3); pls.fit(Xtr[:, idx], ytr)
                        lr = LogisticRegression(max_iter=2000).fit(pls.transform(Xtr[:, idx]), ytr)
                        pe = lr.predict_proba(pls.transform(Xe))[:, 1]
                    else:
                        m.fit(Xtr[:, idx], ytr); pe = m.predict_proba(Xe)[:, 1]
            else:
                cols = select_genes(se, Xtr, ytr)
                ok = [c for c in cols if genes[c] in pos]
                if len(ok) == 0: ok = cols[:1]
                m = mk(cl)
                if m == 'pls':
                    pls = PLSRegression(n_components=3); pls.fit(Xtr[:, ok], ytr)
                    lr = LogisticRegression(max_iter=2000).fit(pls.transform(Xtr[:, ok]), ytr)
                    pe = lr.predict_proba(pls.transform(Xe[:, [pos[genes[c]] for c in ok]]))[:, 1]
                else:
                    m.fit(Xtr[:, ok], ytr); pe = m.predict_proba(Xe[:, [pos[genes[c]] for c in ok]])[:, 1]
            if len(np.unique(ye)) > 1:
                aucs_ext[k].append(roc_auc_score(ye, pe))
    aucs_tr = roc_auc_score(y, oof)
    return aucs_tr, {k: (np.mean(v) if v else np.nan) for k, v in aucs_ext.items()}, oof

rows = []
t0 = time.time()
for i, (se, cl) in enumerate(combos):
    name = se if cl is None else f'{se}+{cl}'
    try:
        a_tr, a_ext, oof = eval_combo(se, cl, X, y, EXT)
        rows.append({'combo': name, 'selector': se, 'classifier': cl or '-', 'AUC_train': a_tr,
                     **{f'AUC_{k}': v for k, v in a_ext.items()}})
    except Exception as e:
        rows.append({'combo': name, 'selector': se, 'classifier': cl or '-', 'AUC_train': np.nan, 'error': str(e)[:120]})
    if (i + 1) % 10 == 0: print(f'{i+1}/{len(combos)} {name} elapsed {time.time()-t0:.0f}s', flush=True)
auc_df = pd.DataFrame(rows)
auc_df['AUC_mean_ext'] = auc_df[[c for c in auc_df.columns if c.startswith('AUC_GSE')]].mean(axis=1)
auc_df.to_csv(f'{RES}/ml116_auc.csv', index=False)
print('combos with train AUC>0.7:', (auc_df.AUC_train > 0.7).sum(), flush=True)

# ---------- Fig3A heatmap ----------
mat = auc_df.set_index('combo')[['AUC_train', 'AUC_GSE23400', 'AUC_GSE38129']]
mat = mat.loc[mat.AUC_train.sort_values(ascending=False).index]
plt.figure(figsize=(10, 26))
sns.heatmap(mat, cmap='RdYlBu_r', vmin=0.5, vmax=1, annot=True, fmt='.2f', annot_kws={'size': 6},
            cbar_kws={'label': 'AUC'})
plt.title('116 ML combinations — AUC (train / external)')
plt.tight_layout(); plt.savefig(f'{FIG}/fig3A_ml116_heatmap.png', dpi=150); plt.close()

# ---------- best combo & final signature ----------
best = auc_df.sort_values('AUC_train', ascending=False).iloc[0]
print('BEST:', best.combo, best.AUC_train, flush=True)
se, cl = best.selector, (None if best.classifier == '-' else best.classifier)
if se.startswith('Stepglm') and cl is None:
    cols = stepglm(X, y, se.split('[')[1].rstrip(']'))
elif cl is None:
    m = mk(se); m.fit(X, y)
    c = np.abs(m.coef_[0]); cols = list(np.where(c > 1e-8)[0]) or list(np.argsort(c)[::-1][:10])
else:
    cols = select_genes(se, X, y)
core = [genes[i] for i in cols]
print('reproduced core genes:', core, flush=True)
json.dump({'best_combo': best.combo, 'AUC_train': float(best.AUC_train), 'core_genes': core},
          open(f'{RES}/best_model.json', 'w'), indent=1)

# final model on core genes (logistic for nomogram + RF for SHAP later)
Xc = merged[core].values
sc = StandardScaler().fit(Xc)
lr = LogisticRegression(C=1.0, max_iter=5000).fit(sc.transform(Xc), y)
rf = RandomForestClassifier(n_estimators=500, random_state=RNG, n_jobs=2).fit(Xc, y)

# single-gene AUC
sg = []
for g in core:
    v = merged[g].values
    a = roc_auc_score(y, v)
    sg.append({'gene': g, 'AUC': max(a, 1 - a), 'direction': 'up' if a >= 0.5 else 'down'})
pd.DataFrame(sg).to_csv(f'{RES}/single_gene_auc.csv', index=False)

# combined ROC: OOF logistic + bootstrap CI
oof = np.zeros(len(y))
for tr, te in StratifiedKFold(5, shuffle=True, random_state=RNG).split(Xc, y):
    s2 = StandardScaler().fit(Xc[tr])
    m2 = LogisticRegression(C=1.0, max_iter=5000).fit(s2.transform(Xc[tr]), y[tr])
    oof[te] = m2.predict_proba(s2.transform(Xc[te]))[:, 1]
auc_comb = roc_auc_score(y, oof)
boots = []
rng = np.random.RandomState(RNG)
for _ in range(500):
    idx = rng.randint(0, len(y), len(y))
    if len(np.unique(y[idx])) < 2: continue
    boots.append(roc_auc_score(y[idx], oof[idx]))
ci = np.percentile(boots, [2.5, 97.5])
json.dump({'AUC_combined': float(auc_comb), 'CI95': [float(ci[0]), float(ci[1])]},
          open(f'{RES}/combined_roc_ci.json', 'w'), indent=1)
print('combined AUC', auc_comb, ci, flush=True)

# Fig3B ROC train + external (final logistic on core)
plt.figure(figsize=(7, 6))
fpr, tpr, _ = roc_curve(y, oof)
plt.plot(fpr, tpr, label=f'Train (AUC={auc_comb:.3f})', lw=2)
for k, (Xe, ye, common) in EXT.items():
    ok = [c for c in core if c in common]
    if len(np.unique(ye)) < 2 or not ok: continue
    s2 = StandardScaler().fit(Xc[:, [core.index(c) for c in ok]])
    m2 = LogisticRegression(C=1.0, max_iter=5000).fit(s2.transform(Xc[:, [core.index(c) for c in ok]]), y)
    pe = m2.predict_proba(s2.transform(Xe[:, [common.index(c) for c in ok]]))[:, 1]
    a = roc_auc_score(ye, pe)
    f1, t1, _ = roc_curve(ye, pe)
    plt.plot(f1, t1, label=f'{k} (AUC={a:.3f})', lw=1.5)
plt.plot([0, 1], [0, 1], 'k--', lw=1)
plt.xlabel('1 - Specificity'); plt.ylabel('Sensitivity'); plt.legend(); plt.title('Final signature ROC')
plt.tight_layout(); plt.savefig(f'{FIG}/fig3B_roc_train_ext.png', dpi=150); plt.close()

# ---------- nomogram ----------
coef = lr.coef_[0]; intercept = lr.intercept_[0]
Xs = sc.transform(Xc)
lp = Xs @ coef
plt.figure(figsize=(11, 3 + 0.55 * len(core)))
n = len(core)
ax = plt.gca(); ax.set_xlim(0, 100); ax.set_ylim(-n - 2.5, 2.5); ax.axis('off')
def axis_line(ypos, ticks, labels, title):
    ax.plot([10, 90], [ypos, ypos], 'k-', lw=1)
    for t, lb in zip(ticks, labels):
        ax.plot([t, t], [ypos, ypos - 0.12], 'k-', lw=1)
        ax.text(t, ypos + 0.18, lb, ha='center', fontsize=7)
    ax.text(0, ypos, title, ha='left', fontsize=8, va='center')
points_total = np.abs(coef) * (Xs.max(axis=0) - Xs.min(axis=0))
scale = 80 / points_total.sum() if points_total.sum() > 0 else 1
axis_line(1.5, np.linspace(10, 90, 9), [f'{v:.0f}' for v in np.linspace(0, 100, 9)], 'Points')
for i, g in enumerate(core):
    ypos = -i * 0.9
    lo, hi = Xc[:, i].min(), Xc[:, i].max()
    tk = np.linspace(lo, hi, 5)
    pts = (tk - lo) / (hi - lo + 1e-9) * points_total[i] * scale + 10
    axis_line(ypos, pts, [f'{v:.1f}' for v in tk], g)
tot = np.linspace(0, points_total.sum() * scale, 6) + 10
risk = 1 / (1 + np.exp(-(np.linspace(lp.min(), lp.max(), 6))))
axis_line(-n * 0.9 - 0.6, tot, [f'{v:.2f}' for v in risk], 'Risk')
plt.title(f'Nomogram — {best.combo} signature')
plt.tight_layout(); plt.savefig(f'{FIG}/fig3C_nomogram.png', dpi=150); plt.close()

# ---------- calibration ----------
from sklearn.calibration import calibration_curve
prob = lr.predict_proba(Xs)[:, 1]
plt.figure(figsize=(6, 6))
for b in range(200):
    idx = rng.randint(0, len(y), len(y))
    pb = lr.predict_proba(Xs[idx])[:, 1]
    ft, mp_ = calibration_curve(y[idx], pb, n_bins=5, strategy='quantile')
    plt.plot(mp_, ft, 'gray', alpha=0.08, lw=1)
ft, mp_ = calibration_curve(y, prob, n_bins=5, strategy='quantile')
plt.plot(mp_, ft, 'o-', color='red', lw=2, label='Apparent')
plt.plot([0, 1], [0, 1], 'k--', label='Ideal')
plt.xlabel('Predicted probability'); plt.ylabel('Observed frequency'); plt.legend(); plt.title('Calibration (bootstrap 200)')
plt.tight_layout(); plt.savefig(f'{FIG}/fig3D_calibration.png', dpi=150); plt.close()

# ---------- DCA ----------
th = np.linspace(0.01, 0.99, 99)
nb_model, nb_all = [], []
prev = y.mean()
for t in th:
    pred = (prob >= t).astype(int)
    tp = np.sum((pred == 1) & (y == 1)); fp = np.sum((pred == 1) & (y == 0))
    nb_model.append(tp / len(y) - fp / len(y) * t / (1 - t))
    nb_all.append(prev - (1 - prev) * t / (1 - t))
plt.figure(figsize=(7, 5))
plt.plot(th, nb_model, 'r-', lw=2, label='Signature')
plt.plot(th, nb_all, 'b-', lw=1.5, label='Treat all')
plt.axhline(0, color='k', lw=1, label='Treat none')
plt.xlabel('Threshold probability'); plt.ylabel('Net benefit'); plt.legend(); plt.title('Decision curve analysis')
plt.ylim(-0.1, max(nb_model) + 0.1)
plt.tight_layout(); plt.savefig(f'{FIG}/fig3E_dca.png', dpi=150); plt.close()
print('STEP3 DONE', flush=True)