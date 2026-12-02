#!/bin/bash
# Wait for both reference files, then benchmark each route separately.
cd /c/IndiskaAI/siRNA/sirna-offtarget
PY=.venv/Scripts/python.exe
D=data/cache/refdata/human/gencode-50
last=0; stall=0
for i in $(seq 1 720); do
  n=$(ls $D/*.fa.gz 2>/dev/null | wc -l)
  [ "$n" -ge 2 ] && { echo "FETCH COMPLETE after ~$((i*10))s"; break; }
  cur=$( { du -sb $D 2>/dev/null | cut -f1; } )
  if [ "${cur:-0}" -le "$last" ]; then stall=$((stall+1)); else stall=0; fi
  if [ "$stall" -ge 90 ]; then echo "ABORT: no progress for 15 min at $((last/1048576)) MiB"; exit 1; fi
  last=${cur:-0}
  sleep 10
done
echo; echo "######## VERIFY ########"
$PY -m sirna_ot.cli verify --species human || exit 1
echo; echo "######## SEED ROUTE ########"
$PY scripts/benchmark_transcriptome.py --routes seed --out reports/seed 2>&1
echo; echo "######## NEAR-MATCH ROUTE ########"
timeout 5400 $PY scripts/benchmark_transcriptome.py --routes near_match --out reports/nearmatch 2>&1
rc=$?
[ $rc -eq 124 ] && echo "NEAR-MATCH EXCEEDED 90 MIN - stopped. This is itself the finding."
echo "done rc=$rc"
