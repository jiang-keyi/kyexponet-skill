#!/bin/bash
cd "$(dirname "$0")/../data"
URL="https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE196756&format=file&file=GSE196756_RAW.tar"
T=221644800
S=$(stat -c%s GSE196756_RAW.tar)
N=8
CH=$(( (T - S + N - 1) / N ))
echo "start S=$S chunk=$CH"
for i in $(seq 0 $((N-1))); do
  (
    st=$(( S + i * CH )); en=$(( st + CH - 1 )); [ $en -ge $T ] && en=$((T-1))
    [ $st -ge $T ] && exit 0
    want=$(( en - st + 1 ))
    for try in $(seq 1 40); do
      have=$(stat -c%s raw_chunk_$i 2>/dev/null || echo 0)
      [ "$have" -ge "$want" ] && { echo "chunk$i OK"; break; }
      curl -sL --max-time 280 -r $((st+have))-${en} -o raw_append_$i "$URL"
      cat raw_append_$i >> raw_chunk_$i 2>/dev/null; rm -f raw_append_$i
    done
  ) &
done
wait
ok=1
for i in $(seq 0 $((N-1))); do
  st=$(( S + i * CH )); en=$(( st + CH - 1 )); [ $en -ge $T ] && en=$((T-1))
  [ $st -ge $T ] && continue
  sz=$(stat -c%s raw_chunk_$i 2>/dev/null || echo 0); want=$(( en - st + 1 ))
  [ "$sz" -ge "$want" ] || { echo "chunk$i MISSING $sz/$want"; ok=0; }
done
if [ $ok = 1 ]; then
  cat GSE196756_RAW.tar $(for i in $(seq 0 $((N-1))); do st=$(( S + i * CH )); [ $st -lt $T ] && echo raw_chunk_$i; done) > raw_full.tar
  if [ "$(stat -c%s raw_full.tar)" = "$T" ] && tar -tf raw_full.tar >/dev/null 2>&1; then
    mv raw_full.tar GSE196756_RAW.tar; rm -f raw_chunk_*; echo RAW_OK $T
  else echo RAW_BAD; fi
else echo RAW_INCOMPLETE; fi
for i in $(seq 1 12); do
  rm -f pmjar.txt
  curl -sL --max-time 90 -c pmjar.txt -A "Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/126.0" -o pm_s1.html -X POST "https://lilab-ecust.cn/pharmmapper/submitjob.html" -F "file=@bap_3d.sdf" -F "email=bap.repro@example.com" -F "describe=BaP reproduction"
  code=$(curl -sL --max-time 90 -b pmjar.txt -A "Mozilla/5.0 (Windows NT 10.0; Win64; x64) Chrome/126.0" -e "https://lilab-ecust.cn/pharmmapper/submitjob.html" -o pm_s2.json -w "%{http_code}" -X POST "https://lilab-ecust.cn/pharmmapper/submitdb.html" -F "d0=Y" -F "d1=300" -F "d2=4" -F "d3=500" -F "d4=1" -F "d5=500" -F "d6=N" -F "d7=MMFF94" -F "d8=1" -F "d9=300" -F "d10=N" -F "d11=Y" -F "d12=2.0" -F "d13=90" -F "d14=1.0" -F "d15=1.0" -F "d16=1.0" -F "d17=1.0" -F "d18=1.0" -F "d19=1.0" -F "d20=0" -F "d21=0" -F "d22=0" -F "d23=0" -F "d24=0" -F "d25=0")
  echo "pm2 try$i code=$code"; head -c 300 pm_s2.json 2>/dev/null; echo
  if [ "$code" = "200" ] && grep -q '"status":0' pm_s2.json; then echo PM_JOB_OK; break; fi
  sleep 20
done
echo FETCH5_DONE