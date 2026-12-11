#!/bin/bash
# Exp 721 run: usage ./run721.sh BINDIR   (BINDIR receives a<l>.bin, 20,000,001 bytes each, not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/mockf
L=79,83,89,97,101,103,107,109,113
s=$(date +%s)
../../lib/primelab/mockf 20000000 "$1" $L
python3 f721.py "$1" lmfdb $L > out721.txt
echo "seconds $(( $(date +%s) - s ))" > time721.txt
