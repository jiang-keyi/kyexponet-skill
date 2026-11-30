"""Central config for the exposure x disease pipeline.
All scripts read CFG from here. Defaults reproduce the delivered BaP x ESCC run exactly.
To run a NEW direction: drop a config.json at BASE (see config_template.json) — no script edits.
"""
import os, json

BASE = os.environ.get('PIPE_BASE') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

DEFAULTS = {
    "exposure": {
        "name": "Benzo[a]pyrene", "pubchem_cid": 2336, "chembl_id": "CHEMBL31184",
        "smiles": "C1=CC=C2C3=C4C(=CC2=C1)C=CC5=C4C(=CC=C5)C=C3", "sdf": "bap_3d.sdf",
    },
    "disease": {
        "name": "ESCC",
        "discovery_geo": {"GSE157804": "GPL20115", "GSE161533": "GPL570", "GSE20347": "GPL571"},
        "external_geo": {"GSE23400": "GPL96", "GSE38129": "GPL571"},
        "descriptive_geo": {"GSE26886": "GPL570"},
        "singlecell_geo": "GSE196756", "singlecell_tar": "GSE196756_RAW.tar",
        "tcga_cohort": "ESCA",
        "tcga_expr": "TCGA_ESCA_HiSeqV2.gz", "tcga_surv": "ESCA_survival.txt", "tcga_clin": "ESCA_clinicalMatrix",
    },
    "group_override": {},           # {GSMxxxx: 'tumor'|'normal'} manual override, wins over heuristics
    "candidate_pool_mode": "auto",  # auto|reference|live|mixed
    "anchor_core_genes": ["ACOT9","ACOX3","AURKA","HMGCR","INHBA","MMP3","MSR1","SHC1","SORT1","MAOB","MMP13","CDK4"],
    "deg_thresholds": {"fdr": 0.05, "abs_log2fc": 0.585},
    "string_score": 0.4,
    "ml": {"cv_folds": 5, "auc_threshold": 0.7, "seed": 42},
    "singlecell": {"doublet": False, "integrate": False, "leiden_res": 0.6,
                   "exclude": ["GSM5900220"]},  # known-corrupt source sample
    "markers": {
        "Epithelial": ["EPCAM","KRT5","KRT14","KRT18"],
        "T": ["CD3D","CD3E","CD2"],
        "B": ["CD79A","MS4A1","CD19"],
        "Monocyte": ["CD14","LYZ","S100A8"],
        "Neutrophil": ["FCGR3B","CSF3R","S100A9"],
        "Endothelial": ["PECAM1","VWF","CDH5"],
        "Fibroblasts": ["COL1A1","COL1A2","DCN","LUM"],
        "Tissue stem": ["KRT15","SOX2","TP63"],
        "CMP": ["CD34","GATA2","KIT"],
    },
    "docking_targets": [
        ["MAOB","2v5z",-13.8],["AURKA","3e5a",-11.2],["INHBA","1s4y",-10.4],["MMP3","1b8y",-10.1],
        ["CDK4","2w96",-9.4],["MMP13","1xuc",-8.8],["SORT1","4y7i",-8.7],["SHC1","1m4z",-7.5],
        ["HMGCR","1hw8",-7.4],["MSR1","2oxl",-6.9],
    ],
    "ihc_antibodies": {"AURKA": "Proteintech 10297-1-AP", "MMP13": "Proteintech 18165-1-AP"},
}

def _deep_merge(base, over):
    out = dict(base)
    for k, v in (over or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _deep_merge(out[k], v)
        else:
            out[k] = v
    return out

def load():
    cfg = DEFAULTS
    p = os.path.join(BASE, "config.json")  # user-provided; copy config_template.json -> config.json to switch direction
    if os.path.exists(p):
        try:
            cfg = _deep_merge(cfg, json.load(open(p)))
        except Exception:
            pass
    return cfg

CFG = load()