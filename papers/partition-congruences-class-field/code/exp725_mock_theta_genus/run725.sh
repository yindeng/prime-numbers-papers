#!/bin/bash
# Exp 725: usage ./run725.sh WORKDIR (receives a11.bin, 40 MB, not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/mockf
Q=5,7,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113
s=$(date +%s)
python3 share725.py $Q 2000 725 20000001 40000000 > share725.txt
../../lib/primelab/mockf 40000000 "$1" 11
python3 z725.py "$1/a11.bin" 20000001 40000000 $Q > z725.txt
echo "seconds $(( $(date +%s) - s ))" > time725.txt
