#!/bin/bash
# Exp 729: usage ./run729.sh WORKDIR (receives the a_p files, not committed)
set -e
W=$(realpath "$1")   # absolute, since the twist runs cd into lib (review fix after the run)
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
s=$(date +%s)
../../lib/primelab/ecapbsgs -1296 11664 -2 -3 7800000 > "$W/ap37.txt"
../../lib/primelab/ecapbsgs -7155 219726 -1 1 20700000 > "$W/ap66.txt"
(cd ../../lib && python3 -m primelab.twistfam 37a "$W/ap37.txt" 120001 200000) > out729_37a.txt &
(cd ../../lib && python3 -m primelab.twistfam 66a "$W/ap66.txt" 300001 400000) > out729_66a.txt
wait
echo "seconds $(( $(date +%s) - s ))" > time729.txt
python3 ana729.py 37a out729_37a.txt > ana729_37a.txt
python3 ana729.py 66a out729_66a.txt > ana729_66a.txt
