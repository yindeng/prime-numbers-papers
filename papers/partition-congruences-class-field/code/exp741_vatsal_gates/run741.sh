#!/bin/bash
# Exp 741: ./run741.sh WORKDIR (receives ap35.txt, ap38.txt, h737; not committed).
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
gcc -O2 -o "$W/h737" ../exp737_11a_mod5_cap/h737.c
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs -1728 30672 0 1 6000000 > "$W/ap35.txt"
../../lib/primelab/ecapbsgs -27 55350 1 -1 6000000 > "$W/ap38.txt"
pids=()
declare -A OM=([35]=2.205044276102 [38]=2.355962421378)
for c in 35 38; do
  python3 tw741.py $c "$W/ap$c.txt" 3 106000 ${OM[$c]} > part741_${c}_a.txt & pids+=($!)
  python3 tw741.py $c "$W/ap$c.txt" 106001 150000 ${OM[$c]} > part741_${c}_b.txt & pids+=($!)
done
st=0; for p in "${pids[@]}"; do wait "$p" || st=1; done
if [ $st -ne 0 ] || grep -q '^# stop' part741_*.txt; then echo "worker failed or a_n insufficient" >&2; exit 1; fi
for c in 35 38; do
  cat part741_${c}_a.txt part741_${c}_b.txt > out741_$c.txt
  grep -v '^#' out741_$c.txt | awk '{print $1}' | "$W/h737" > h741_$c.txt
done
echo "seconds $(( $(date +%s) - s ))" > time741.txt
