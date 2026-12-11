#!/bin/bash
# Exp 738: ./run738.sh WORKDIR (receives ap14.txt, ap26.txt, h737; not committed)
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
gcc -O2 -o "$W/h737" ../exp737_11a_mod5_cap/h737.c
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs 5805 -285714 -1 -2 2500000 > "$W/ap14.txt"
../../lib/primelab/ecapbsgs -3483 121014 1 -3 2000000 > "$W/ap26.txt"
pids=()
for r in "14a 30001 73800" "14a 73801 100000" "26b 1501 42400" "26b 42401 60000"; do
  set -- $r; python3 tw738.py $1 "$W/ap${1%?}.txt" $2 $3 > part738_$1_$2.txt & pids+=($!)
done
st=0; for p in "${pids[@]}"; do wait "$p" || st=1; done
if [ $st -ne 0 ] || grep -q '^# stop' part738_*.txt; then echo "worker failed or a_n insufficient" >&2; exit 1; fi
for c in 14a 26b; do
  cat $(ls part738_${c}_*.txt | sort -t_ -k3 -n) > out738_$c.txt
  grep -v '^#' out738_$c.txt | awk '{print $1}' | "$W/h737" > h738_$c.txt
done
echo "seconds $(( $(date +%s) - s ))" > time738.txt
