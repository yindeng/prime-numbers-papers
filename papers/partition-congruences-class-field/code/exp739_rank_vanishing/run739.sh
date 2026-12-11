#!/bin/bash
# Exp 739: ./run739.sh WORKDIR (receives ap14.txt, ap26.txt, h737; not committed). About 1 hour on 4 cores.
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
gcc -O2 -o "$W/h737" ../exp737_11a_mod5_cap/h737.c
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs 5805 -285714 -1 -2 7200000 > "$W/ap14.txt"
../../lib/primelab/ecapbsgs -3483 121014 1 -3 6600000 > "$W/ap26.txt"
pids=()
for r in "14a 100001 223607" "14a 223608 300000" "26b 60001 147648" "26b 147649 200000"; do
  set -- $r; python3 ../exp738_torsion_gates/tw738.py $1 "$W/ap${1%?}.txt" $2 $3 > part739_$1_$2.txt & pids+=($!)
done
st=0; for p in "${pids[@]}"; do wait "$p" || st=1; done
if [ $st -ne 0 ] || grep -q '^# stop' part739_*.txt; then echo "worker failed or a_n insufficient" >&2; exit 1; fi
for c in 14a 26b; do
  cat $(ls part739_${c}_*.txt | sort -t_ -k3 -n) > out739_$c.txt
  grep -v '^#' out739_$c.txt | awk '{print $1}' | "$W/h737" > h739_$c.txt
done
python3 rank739.py 3 out739_14a.txt h739_14a.txt > rank739_14a.txt
python3 rank739.py 7 out739_26b.txt h739_26b.txt > rank739_26b.txt
echo "seconds $(( $(date +%s) - s ))" > time739.txt
