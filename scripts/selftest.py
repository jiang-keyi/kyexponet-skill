"""Smoke self-test: catch library API drift on a NEW machine before the real run.
Uses tiny synthetic data; does NOT touch real results. Exit code !=0 if any check fails."""
import sys, traceback
import numpy as np

checks = []
def check(name, fn):
    try:
        fn(); checks.append((name, 'PASS', ''))
    except Exception as e:
        checks.append((name, 'FAIL', f'{type(e).__name__}: {e}'))

def t_config():
    from config import CFG
    assert 'disease' in CFG and 'discovery_geo' in CFG['disease']

def t_anndata():
    import anndata as ad, scanpy as sc
    a = ad.AnnData(np.random.poisson(5, (50, 30)).astype(float))
    b = ad.AnnData(np.random.poisson(5, (40, 30)).astype(float))
    c = ad.concat([a, b], join='inner', index_unique='-')
    assert c.n_obs == 90
    sc.pp.normalize_total(c); sc.pp.log1p(c)
    sc.pp.highly_variable_genes(c, n_top_genes=10)
    sc.pp.scale(c, max_value=10); sc.tl.pca(c, n_comps=5)

def t_combat():
    from pycombat import Combat
    X = np.random.randn(60, 20); batch = np.array([0]*30 + [1]*30)  # samples x genes
    Y = Combat().fit_transform(X, batch)
    assert Y.shape == X.shape

def t_limma():
    # components of the mini-limma port (no pipeline-script import, which would execute it)
    import statsmodels.api as sm
    from scipy import stats
    from statsmodels.stats.multitest import multipletests
    X = np.random.randn(30, 5); y = np.array([1]*15 + [0]*15)
    D = np.column_stack([np.ones(30), y])
    sm.OLS(X, D).fit()
    multipletests(stats.f.sf(np.random.rand(20), 2, 20), method='fdr_bh')

def t_nusvr():
    from sklearn.svm import NuSVR
    X = np.random.randn(80, 22); y = X[:, 0] + 0.1*np.random.randn(80)
    NuSVR(nu=0.25, C=1.0, kernel='linear').fit(X, y)

def t_stepglm():
    # the 12 algorithm constructors used by the 116-combo grid (no pipeline-script import)
    from sklearn.linear_model import LogisticRegression, RidgeClassifier
    from sklearn.ensemble import RandomForestClassifier, GradientBoostingClassifier, ExtraTreesClassifier
    from sklearn.svm import SVC
    from sklearn.naive_bayes import GaussianNB
    from sklearn.discriminant_analysis import LinearDiscriminantAnalysis
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.neural_network import MLPClassifier
    from xgboost import XGBClassifier
    for m in [LogisticRegression(penalty='l1', solver='liblinear'), LogisticRegression(penalty='l2'),
              RidgeClassifier(), RandomForestClassifier(), GradientBoostingClassifier(), ExtraTreesClassifier(),
              SVC(probability=True), GaussianNB(), LinearDiscriminantAnalysis(), KNeighborsClassifier(),
              MLPClassifier(), XGBClassifier()]:
        X = np.random.randn(40, 6); y = np.array([1]*20 + [0]*20)
        m.fit(X, y)

def t_vina():
    from vina import Vina
    from meeko import MoleculePreparation
    Vina(sf_name='vina', cpu=1, seed=1, verbosity=0)

def t_shap():
    import shap
    from sklearn.ensemble import RandomForestClassifier
    X = np.random.randn(40, 5); y = np.array([1]*20 + [0]*20)
    m = RandomForestClassifier(n_estimators=10).fit(X, y)
    shap.TreeExplainer(m).shap_values(X)

for name, fn in [('config', t_config), ('anndata/scanpy', t_anndata), ('pycombat', t_combat),
                 ('mini-limma', t_limma), ('NuSVR', t_nusvr), ('stepglm+12algos', t_stepglm),
                 ('vina/meeko', t_vina), ('shap', t_shap)]:
    check(name, fn)

bad = 0
for name, st, msg in checks:
    print(f'[{st}] {name} {msg}')
    bad += (st == 'FAIL')
print('SELFTEST', 'OK' if bad == 0 else f'{bad} FAILURES')
sys.exit(1 if bad else 0)