#!/bin/bash
# Exp 736: ./run736.sh WORKDIR (receives ap11.txt, not committed); about 30 min on 4 cores
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
export PYTHONPATH=$(realpath ../../lib)
s=$(date +%s)
../../lib/primelab/ecapbsgs -13392 -1080432 -2 -1 5500000 > "$W/ap11.txt"
pids=()
for r in "100001 137500" "137501 175000" "175001 212500" "212501 250000"; do
  set -- $r; python3 tw736.py "$W/ap11.txt" $1 $2 2.9176332339 > part736_$1.txt & pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
if grep -q '^# stop' part736_*.txt; then echo "a_n insufficient" >&2; exit 1; fi
echo "seconds $(( $(date +%s) - s ))" > time736.txt
cat part736_100001.txt part736_137501.txt part736_175001.txt part736_212501.txt > out736.txt
python3 ../exp731_twist_discretisation/disc731.py 37a out736.txt > ln736.txt
python3 ../exp732_rmt_lower_tail/rmt732.py 37a out736.txt > rmt736.txt
