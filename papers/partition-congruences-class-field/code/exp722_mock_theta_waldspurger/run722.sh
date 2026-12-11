#!/bin/bash
# Exp 722: usage ./run722.sh WORKDIR  (WORKDIR receives ap.txt, about 0.9 MB, and a11.bin; not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecap primelab/mockf
s=$(date +%s)
../../lib/primelab/ecap 1 0 1 -6 4 1000000 > "$1/ap.txt"
../../lib/primelab/mockf 1000 "$1" 11
python3 l722.py "$1/ap.txt" "$1/a11.bin" 1501 100000 > out722.txt
echo "seconds $(( $(date +%s) - s ))" > time722.txt
