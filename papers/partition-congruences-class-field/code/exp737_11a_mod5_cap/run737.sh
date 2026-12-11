#!/bin/bash
# Exp 737: ./run737.sh WORKDIR (receives ap11.txt, not committed); about 90 min on 4 cores
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
gcc -O2 -o "$W/h737" h737.c
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs -13392 -1080432 -2 -1 11000000 > "$W/ap11.txt"
pids=()
for r in "250001 330719" "330720 395285" "395286 450694" "450695 500000"; do
  set -- $r; python3 ../exp736_twists_11a/tw736.py "$W/ap11.txt" $1 $2 2.9176332339 > part737_$1.txt & pids+=($!)
done
st=0; for p in "${pids[@]}"; do wait "$p" || st=1; done
if [ $st -ne 0 ] || grep -q '^# stop' part737_*.txt; then echo "worker failed or a_n insufficient" >&2; exit 1; fi
cat part737_250001.txt part737_330720.txt part737_395286.txt part737_450695.txt > out737.txt
grep -v '^#' out737.txt | awk '{print $1}' | "$W/h737" > h737.txt
echo "seconds $(( $(date +%s) - s ))" > time737.txt
