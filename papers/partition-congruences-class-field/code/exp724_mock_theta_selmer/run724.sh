#!/bin/bash
# Exp 724: usage ./run724.sh WORKDIR (receives a11.bin, 20 MB, not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/mockf
s=$(date +%s)
../../lib/primelab/mockf 20000000 "$1" 11
python3 sel724.py "$1/a11.bin" 2000001 20000000 40000 724 > out724.txt
echo "seconds $(( $(date +%s) - s ))" > time724.txt
