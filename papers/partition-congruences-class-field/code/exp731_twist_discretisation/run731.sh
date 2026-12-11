#!/bin/bash
# Exp 731: usage ./run731.sh WORKDIR (receives the a_p files, not committed)
set -e
W=$(realpath "$1")
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecapbsgs
s=$(date +%s)
../../lib/primelab/ecapbsgs -1296 11664 -2 -3 11700000 > "$W/ap37.txt"
../../lib/primelab/ecapbsgs -7155 219726 -1 1 25900000 > "$W/ap66.txt"
(cd ../../lib && python3 -m primelab.twistfam 37a "$W/ap37.txt" 200001 300000) > out731_37a.txt &
(cd ../../lib && python3 -m primelab.twistfam 66a "$W/ap66.txt" 400001 500000) > out731_66a.txt
wait
echo "seconds $(( $(date +%s) - s ))" > time731.txt
python3 disc731.py 37a out731_37a.txt > disc731_37a.txt
python3 disc731.py 66a out731_66a.txt > disc731_66a.txt
