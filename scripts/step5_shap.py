#!/usr/bin/env python3
"""BaP x ESCC reproduction — Step 5: SHAP interpretation (paper Fig5).
TreeExplainer on the RF signature model (12/core genes); bar / beeswarm / dependence / force.
Usage: step5_shap.py [repro|paper12]
"""
import json, sys, warnings
import numpy as np
import pandas as pd
import shap
from sklearn.ensemble import RandomForestClassifier
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

warnings.filterwarnings('ignore')
import os as _os
BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
RES = f"{BASE}/results"
FIG = f"{RES}/figs"
MODE = sys.argv[1] if len(sys.argv) > 1 else 'repro'
from config import CFG
PAPER12 = CFG['anchor_core_genes']
core = json.load(open(f'{RES}/best_model.json'))['core_genes'] if MODE == 'repro' else PAPER12

merged = pd.read_pickle(f'{RES}/merged_corrected.pkl')
ms = json.load(open(f'{RES}/merged_samples.json'))
y = np.array([1 if g == 'tumor' else 0 for g in ms['group']])
X = merged[core]
rf = RandomForestClassifier(n_estimators=500, random_state=42, n_jobs=2).fit(X.values, y)
expl = shap.TreeExplainer(rf)
sv = expl.shap_values(X.values)
if isinstance(sv, list): sv = sv[1]
if sv.ndim == 3: sv = sv[:, :, 1]
base = expl.expected_value
if isinstance(base, (list, np.ndarray)): base = base[1]

mean_abs = np.abs(sv).mean(axis=0)
order = np.argsort(mean_abs)[::-1]
pd.DataFrame({'gene': np.array(core)[order], 'mean_abs_shap': mean_abs[order]}).to_csv(f'{RES}/shap_bar_{MODE}.csv', index=False)
print('SHAP bar:', dict(zip(np.array(core)[order], np.round(mean_abs[order], 4))), flush=True)

plt.figure()
shap.summary_plot(sv, X.values, feature_names=core, plot_type='bar', show=False, max_display=len(core))
plt.title('SHAP mean(|value|) — signature RF')
plt.tight_layout(); plt.savefig(f'{FIG}/fig5A_shap_bar_{MODE}.png', dpi=150); plt.close('all')
plt.figure()
shap.summary_plot(sv, X.values, feature_names=core, show=False, max_display=len(core))
plt.tight_layout(); plt.savefig(f'{FIG}/fig5B_shap_beeswarm_{MODE}.png', dpi=150); plt.close('all')
top2 = np.array(core)[order[:2]]
plt.figure()
shap.dependence_plot(top2[0], sv, X.values, feature_names=core, interaction_index=top2[1], show=False)
plt.tight_layout(); plt.savefig(f'{FIG}/fig5C_shap_dependence_{MODE}.png', dpi=150); plt.close('all')
# force: one low-risk (normal) and one tumor sample
proba = rf.predict_proba(X.values)[:, 1]
i_low = int(np.argmin(proba)); i_high = int(np.argmax(proba))
for idx, tag in [(i_low, 'low'), (i_high, 'high')]:
    fp = shap.force_plot(base, sv[idx], X.values[idx], feature_names=core, matplotlib=True, show=False)
    plt.savefig(f'{FIG}/fig5D_force_{tag}_{MODE}.png', dpi=150, bbox_inches='tight'); plt.close('all')
    print(tag, 'sample base', round(float(base), 4), 'pred', round(float(proba[idx]), 4), flush=True)
json.dump({'base_value': float(base)}, open(f'{RES}/shap_base_{MODE}.json', 'w'))
print('STEP5 DONE', MODE, flush=True)