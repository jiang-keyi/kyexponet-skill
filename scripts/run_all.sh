#!/bin/bash
# Exposure x disease full pipeline. Run from package root.
# Idempotent: a step is skipped if its marker output exists; set FORCE=1 to rerun everything.
# Self-test first (catch library API drift on a new machine); provenance written at the end.
set -e
cd "$(dirname "$0")/.."
PY=${PYTHON:-python3}
mkdir -p results/figs logs

echo "== selftest =="
$PY scripts/selftest.py || { echo "SELFTEST FAILED - fix environment before running"; exit 1; }

run() {  # run <marker> <logfile> <cmd...>
  local marker="$1"; local log="$2"; shift 2
  if [ "${FORCE:-0}" != "1" ] && [ -e "$marker" ]; then
    echo "SKIP (exists): $marker"; return 0
  fi
  "$@" 2>&1 | tee "$log"
}

run results/geo_summary.json            logs/step0.log        $PY scripts/parse_geo.py
run results/merged_expr.pkl             logs/step1.log        $PY scripts/step1_merge_de.py
run results/enrichment_kegg.csv         logs/step2.log        $PY scripts/step2_targets_ppi_enrich.py
run results/best_model.json             logs/step3.log        $PY scripts/step3_ml116.py
run results/tcga_cox_repro.csv          logs/step4_repro.log  $PY scripts/step4_tcga.py repro
run results/tcga_cox_paper12.csv        logs/step4_paper12.log $PY scripts/step4_tcga.py paper12
run results/shap_bar_repro.csv          logs/step5_repro.log  $PY scripts/step5_shap.py repro
run results/shap_bar_paper12.csv        logs/step5_paper12.log $PY scripts/step5_shap.py paper12
run results/sc_cluster_score_repro.csv  logs/step6.log        $PY scripts/step6_scanpy.py
run results/docking_scores.csv          logs/step7.log        $PY scripts/step7_dock.py

$PY scripts/provenance.py
echo ALL_DONE