#!/usr/bin/env python3
"""Parse GEO series matrices -> expression tables + sample groups (step A of BaP x ESCC pipeline)."""
import gzip, re, json, sys
import numpy as np
import pandas as pd

import os as _os
_BASE = _os.environ.get('PIPE_BASE') or _os.path.dirname(_os.path.dirname(_os.path.abspath(__file__)))
DATA = f"{_BASE}/data"
OUT = f"{_BASE}/results"

def read_matrix(path):
    meta = {}
    rows = []
    header = None
    with gzip.open(path, 'rt', errors='replace') as fh:
        in_table = False
        for line in fh:
            line = line.rstrip('\n')
            if line.startswith('!series_matrix_table_begin'):
                in_table = True
                continue
            if line.startswith('!series_matrix_table_end'):
                break
            if in_table:
                parts = line.split('\t')
                if header is None:
                    header = [p.strip('"') for p in parts[1:]]
                else:
                    rows.append((parts[0].strip('"'), [float(x) if x not in ('', 'null', 'NA') else np.nan for x in parts[1:]]))
            elif line.startswith('!'):
                key = line.split('\t')[0]
                vals = [v.strip('"') for v in line.split('\t')[1:]]
                meta.setdefault(key, []).append(vals)
    df = pd.DataFrame([r[1] for r in rows], index=[r[0] for r in rows], columns=header)
    return df, meta

def group_of(meta, i, dataset, gsm=None):
    from config import CFG
    ovr = CFG.get('group_override', {})
    if gsm and gsm in ovr:
        return ovr[gsm]
    title = meta.get('!Sample_title', [[]])[0][i].lower()
    src = meta.get('!Sample_source_name_ch1', [[]])[0][i].lower() if '!Sample_source_name_ch1' in meta else ''
    chars = [c[i].lower() for c in meta.get('!Sample_characteristics_ch1', [])]
    # verified per-dataset heuristics (primary; keep reproduced labels stable)
    if dataset == 'GSE157804':
        return 'tumor' if title.startswith('escc') else 'normal'
    if dataset in ('GSE161533', 'GSE20347'):
        t = [c for c in chars if c.startswith('tissue:')]
        t = t[0] if t else ''
        return 'normal' if 'normal' in t else 'tumor'
    if dataset in ('GSE23400', 'GSE26886', 'GSE38129'):
        blob = title + ' ' + src + ' ' + ' '.join(chars)
        if any(w in blob for w in ('normal', 'non-tumor', 'non tumor', 'adjacent', 'control')):
            return 'normal'
        return 'tumor'
    # generic fallback for UNSEEN datasets: characteristics key:value, then blob
    for c in chars:
        if ':' in c:
            k, v = c.split(':', 1); k = k.strip(); v = v.strip()
            if k in ('tissue', 'tissue type', 'disease state', 'subject', 'group', 'diagnosis',
                     'sample type', 'phenotype', 'source', 'cell type'):
                if any(w in v for w in ('normal', 'adjacent', 'control', 'non-tumor', 'non tumor', 'healthy')):
                    return 'normal'
                if any(w in v for w in ('tumor', 'tumour', 'cancer', 'carcinoma', 'escc', 'malignant')):
                    return 'tumor'
    blob = title + ' ' + src + ' ' + ' '.join(chars)
    if any(w in blob for w in ('normal', 'non-tumor', 'non tumor', 'adjacent', 'control', 'healthy')):
        return 'normal'
    if any(w in blob for w in ('tumor', 'tumour', 'cancer', 'carcinoma', 'escc', 'malignant')):
        return 'tumor'
    return 'unknown'

if __name__ == '__main__':
    import glob
    from config import CFG
    d = CFG['disease']
    datasets = list(d['discovery_geo']) + list(d['external_geo']) + list(d.get('descriptive_geo', {}))
    summary = {}
    for ds in datasets:
        cands = glob.glob(f'{DATA}/{ds}*_series_matrix.txt.gz') or glob.glob(f'{DATA}/{ds}_series_matrix.txt.gz')
        if not cands:
            print('WARN missing series matrix for', ds); continue
        df, meta = read_matrix(cands[0])
        gsms = meta.get('!Sample_geo_accession', [[]])[0]
        groups = [group_of(meta, i, ds, gsms[i] if i < len(gsms) else None) for i in range(df.shape[1])]
        vc = pd.Series(groups).value_counts().to_dict()
        if 'unknown' in vc or 'tumor' not in vc or 'normal' not in vc:
            msg = f'{ds} group inference incomplete: {vc}. Set group_override in config.json.'
            if ds in d['discovery_geo']:
                raise SystemExit('ERROR ' + msg)
            print('WARN', msg)
        plat = meta.get('!Series_platform_id', [['?']])[0][0]
        summary[ds] = {'platform': plat, 'shape': list(df.shape), 'groups': vc,
                       'id_example': list(df.index[:3]),
                       'value_range': [float(np.nanmin(df.values)), float(np.nanmax(df.values))],
                       'median': float(np.nanmedian(df.values))}
        df.to_pickle(f'{OUT}/{ds}_expr.pkl')
        json.dump({'samples': list(df.columns), 'groups': groups}, open(f'{OUT}/{ds}_samples.json', 'w'))
        print(ds, summary[ds])
    json.dump(summary, open(f'{OUT}/geo_summary.json', 'w'), indent=1)