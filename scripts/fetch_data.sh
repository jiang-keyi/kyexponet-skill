#!/bin/bash
# Portable data fetcher for the exposure x disease pipeline (default BaP x ESCC).
# NCBI big files: parallel range chunks (single connection is throttled).
cd "$(dirname "$0")/../data" || exit 1
UA="Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/126.0"
GEO=https://ftp.ncbi.nlm.nih.gov/geo

# ---- GEO series matrices ----
for ds in GSE157804 GSE161533 GSE20347 GSE23400 GSE26886 GSE38129; do
  pre=$(echo $ds | sed -E 's/GSE([0-9]+)nnn/GSE\1nnn/;s/[0-9]{3}$/nnn/')
  [ -s ${ds}_series_matrix.txt.gz ] && gzip -t ${ds}_series_matrix.txt.gz 2>/dev/null && continue
  for i in 1 2 3 4 5 6 7 8; do
    curl -sL -C - --max-time 240 -o ${ds}_series_matrix.txt.gz "$GEO/series/${pre}/${ds}/matrix/${ds}_series_matrix.txt.gz"
    gzip -t ${ds}_series_matrix.txt.gz 2>/dev/null && { echo "$ds OK"; break; }
    sleep 5
  done
done
# GSE23400 has two platforms; use GPL96 subset file name convention
[ -s GSE23400-GPL96_series_matrix.txt.gz ] || cp GSE23400_series_matrix.txt.gz GSE23400-GPL96_series_matrix.txt.gz 2>/dev/null

# ---- platform full tables (annot.gz is 404; use acc.cgi) ----
for pl in GPL570 GPL571 GPL96 GPL20115; do
  [ -s ${pl}_table.txt ] && continue
  curl -sL --max-time 300 -A "$UA" -o ${pl}_table.txt "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${pl}&targ=self&form=text&view=full"
  echo "$pl $(wc -c < ${pl}_table.txt)"
done

# ---- TCGA (xena S3/cbioportal/firehose are dead; use tcga.xenahubs.net) ----
for f in "TCGA.ESCA.sampleMap/HiSeqV2.gz:TCGA_ESCA_HiSeqV2.gz" "TCGA.ESCA.sampleMap/ESCA_survival.txt:ESCA_survival.txt" "TCGA.ESCA.sampleMap/ESCA_clinicalMatrix:ESCA_clinicalMatrix"; do
  src=${f%%:*}; dst=${f##*:}
  [ -s $dst ] || curl -sL --max-time 300 -o $dst "https://tcga.xenahubs.net/download/$src"
done

# ---- LM22 ----
[ -s LM22.txt ] || curl -sL --max-time 60 -o LM22.txt "https://raw.githubusercontent.com/SiYangming/CIBERSORT-DATA/main/LM22.txt"

# ---- PubChem BaP ----
[ -s pubchem_bap.json ] || curl -sL --max-time 60 -o pubchem_bap.json "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2336/property/CanonicalSMILES,IsomericSMILES,MolecularFormula/JSON"
[ -s bap_3d.sdf ] || curl -sL --max-time 60 -o bap_3d.sdf "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2336/SDF?record_type=3d"

# ---- ChEMBL (retry on 500) ----
if [ ! -s chembl_human_targets.json ]; then
  for i in 1 2 3 4 5; do
    curl -s --max-time 120 -o chembl_act_p1.json "https://www.ebi.ac.uk/chembl/api/data/activity.json?molecule_chembl_id=CHEMBL31184&limit=1000"
    grep -q activities chembl_act_p1.json && break; sleep 10
  done
fi

# ---- SwissTargetPrediction (cookie chain; organism param mandatory) ----
if [ ! -s swiss_genes.txt ]; then
  SMILES="C1=CC=C2C3=C4C(=CC2=C1)C=CC5=C4C(=CC=C5)C=C3"
  curl -s -c swjar.txt -A "$UA" -o /dev/null "http://www.swisstargetprediction.ch/"
  job=$(curl -s -b swjar.txt -c swjar.txt -A "$UA" -e "http://www.swisstargetprediction.ch/" -X POST "http://www.swisstargetprediction.ch/predict.php" --data-urlencode "smiles=$SMILES" --data "organism=Homo_sapiens&ioi=2" | grep -oE 'job=[0-9]+' | head -1 | cut -d= -f2)
  echo "swiss job=$job"
  [ -n "$job" ] && curl -s -b swjar.txt -A "$UA" -o sw_res2.html "http://www.swisstargetprediction.ch/result.php?job=$job&organism=Homo_sapiens"
fi

# ---- PharmMapper two-step (often 502; retry) ----
for i in $(seq 1 10); do
  [ -s pm_s2.json ] && grep -q '"status":0' pm_s2.json && break
  rm -f pmjar.txt
  curl -sL --max-time 90 -c pmjar.txt -A "$UA" -o pm_s1.html -X POST "https://lilab-ecust.cn/pharmmapper/submitjob.html" -F "file=@bap_3d.sdf" -F "email=repro@example.com" -F "describe=reproduction"
  curl -sL --max-time 90 -b pmjar.txt -A "$UA" -e "https://lilab-ecust.cn/pharmmapper/submitjob.html" -o pm_s2.json -X POST "https://lilab-ecust.cn/pharmmapper/submitdb.html" -F "d0=Y" -F "d1=300" -F "d2=4" -F "d3=500" -F "d4=1" -F "d5=500" -F "d6=N" -F "d7=MMFF94" -F "d8=1" -F "d9=300" -F "d10=N" -F "d11=Y" -F "d12=2.0" -F "d13=90" -F "d14=1.0" -F "d15=1.0" -F "d16=1.0" -F "d17=1.0" -F "d18=1.0" -F "d19=1.0" -F "d20=0" -F "d21=0" -F "d22=0" -F "d23=0" -F "d24=0" -F "d25=0"
  sleep 20
done

# ---- single-cell RAW.tar: parallel chunks ----
URL="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE196756&format=file&file=GSE196756_RAW.tar"
T=$(curl -sIL --max-time 30 "$URL" | grep -i content-length | tail -1 | tr -dc 0-9)
S=$(stat -c%s GSE196756_RAW.tar 2>/dev/null || echo 0)
if [ -n "$T" ] && [ "$S" -lt "$T" ]; then
  N=8; CH=$(( (T - S + N - 1) / N ))
  for i in $(seq 0 $((N-1))); do
    ( st=$(( S + i * CH )); en=$(( st + CH - 1 )); [ $en -ge $T ] && en=$((T-1)); [ $st -ge $T ] && exit 0
      want=$(( en - st + 1 ))
      for try in $(seq 1 40); do
        have=$(stat -c%s raw_chunk_$i 2>/dev/null || echo 0)
        [ "$have" -ge "$want" ] && break
        curl -sL --max-time 280 -r $((st+have))-${en} -o raw_append_$i "$URL"
        cat raw_append_$i >> raw_chunk_$i 2>/dev/null; rm -f raw_append_$i
      done ) &
  done
  wait
  ok=1
  for i in $(seq 0 $((N-1))); do
    st=$(( S + i * CH )); [ $st -ge $T ] && continue
    en=$(( st + CH - 1 )); [ $en -ge $T ] && en=$((T-1))
    sz=$(stat -c%s raw_chunk_$i 2>/dev/null || echo 0); [ "$sz" -ge $(( en - st + 1 )) ] || ok=0
  done
  if [ $ok = 1 ]; then
    cat GSE196756_RAW.tar $(for i in $(seq 0 $((N-1))); do st=$(( S + i * CH )); [ $st -lt $T ] && echo raw_chunk_$i; done) > raw_full.tar
    [ "$(stat -c%s raw_full.tar)" = "$T" ] && tar -tf raw_full.tar >/dev/null 2>&1 && mv raw_full.tar GSE196756_RAW.tar && rm -f raw_chunk_* && echo RAW_OK
  fi
fi
echo FETCH_DONE