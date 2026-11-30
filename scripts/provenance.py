"""Write results/provenance.json: versions, seed, date, input checksums, config hash.
Run after fetch / before or after pipeline for auditability on another machine."""
import os, json, hashlib, platform, datetime, importlib

BASE = os.environ.get('PIPE_BASE') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, RES = f'{BASE}/data', f'{BASE}/results'

def sha(p, n=1 << 20):
    if not os.path.exists(p):
        return None
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        while True:
            b = f.read(n)
            if not b:
                break
            h.update(b)
    return h.hexdigest()[:16]

PKGS = ['numpy', 'pandas', 'scipy', 'sklearn', 'scanpy', 'anndata', 'pycombat', 'statsmodels',
        'shap', 'matplotlib', 'vina', 'meeko', 'rdkit', 'lifelines', 'scikit_survival']
vers = {}
for p in PKGS:
    try:
        m = importlib.import_module(p)
        vers[p] = getattr(m, '__version__', 'unknown')
    except Exception:
        vers[p] = 'MISSING'

inputs = ['merged_expr.pkl', 'merged_samples.json', 'candidates_82.csv', 'paper_candidates_transcribed.txt',
          'deg_significant.csv', 'best_model.json', 'LM22.txt', 'bap_3d.sdf', 'chembl_human_targets.json',
          'swiss_genes.txt', 'TCGA_ESCA_HiSeqV2.gz', 'ESCA_survival.txt', 'GSE196756_RAW.tar']
prov = {
    'generated_utc': datetime.datetime.utcnow().isoformat() + 'Z',
    'python': platform.python_version(),
    'platform': platform.platform(),
    'seed': 42,
    'package_versions': vers,
    'input_sha256_16': {p: sha(f'{DATA}/{p}') or sha(f'{RES}/{p}') for p in inputs},
    'config_sha256_16': sha(f'{BASE}/config.json'),
}
os.makedirs(RES, exist_ok=True)
json.dump(prov, open(f'{RES}/provenance.json', 'w'), indent=1)
print('provenance written:', f'{RES}/provenance.json')