#!/bin/bash
# Exp 740: ./run740.sh WORKDIR (receives ap11.txt, h737; not committed). About 80 min on 4 cores.
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
gcc -O2 -o "$W/h737" ../exp737_11a_mod5_cap/h737.c
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs -13392 -1080432 -2 -1 15000000 > "$W/ap11.txt"
pids=()
for r in "500001 556776" "556777 608276" "608277 655744" "655745 700000"; do
  set -- $r; python3 ../exp736_twists_11a/tw736.py "$W/ap11.txt" $1 $2 2.9176332339 > part740_$1.txt & pids+=($!)
done
st=0; for p in "${pids[@]}"; do wait "$p" || st=1; done
if [ $st -ne 0 ] || grep -q '^# stop' part740_*.txt; then echo "worker failed or a_n insufficient" >&2; exit 1; fi
cat part740_500001.txt part740_556777.txt part740_608277.txt part740_655745.txt > out740.txt
grep -v '^#' out740.txt | awk '{print $1}' | "$W/h737" > h740.txt
python3 tab740.py out740.txt h740.txt > tab740.txt
echo "seconds $(( $(date +%s) - s ))" > time740.txt
