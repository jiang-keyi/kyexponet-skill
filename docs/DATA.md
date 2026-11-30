# Data sources, sizes and licences

All raw inputs are public and are **downloaded at run time** by `scripts/fetch_data.sh`; they are not
committed to this repository (GitHub is a code host, not a data archive).

| Input | Source | Approx size | Terms |
|---|---|---|---|
| GEO series matrices (GSE157804/161533/20347/23400/26886/38129) | NCBI GEO | 1–20 MB each | public, cite accession |
| Single-cell RAW tar (GSE196756) | NCBI GEO | ~220 MB | public, cite accession |
| TCGA ESCA expression / survival / clinical | UCSC Xena (TCGA hub) | ~11 MB expr | TCGA open-access; follow TCGA publication guidelines |
| LM22 signature | CIBERSORT (Alizadeh et al.) | 144 KB | academic use; cite CIBERSORT |
| Ligand 3D SDF / targets | PubChem CID 2336, ChEMBL CHEMBL31184 | small | PubChem/ChEMBL open data |
| SwissTargetPrediction / PharmMapper targets | web servers | small | server terms; cite tools |

## Regenerating

```bash
bash scripts/fetch_data.sh     # GEO + TCGA + LM22 + ligand + target lists
```

NCBI throttles single connections; the fetcher uses resumable range chunks. If a host is unreachable,
see `docs/SKILL.md` §3 for verified mirrors / fallbacks.

## Archiving processed data (optional, recommended for citation)

For a citable, immutable snapshot of processed tables + figures, deposit them on **Zenodo** (or attach as a
GitHub Release asset) and link the DOI here. Keep the git repo code-only; put anything > ~50 MB in
Releases / Zenodo rather than git history.

## Privacy / ethics

GEO and TCGA open-access data are de-identified public research data; no patient-identifiable information is
included. Comply with each source's usage and publication-acknowledgement requirements.