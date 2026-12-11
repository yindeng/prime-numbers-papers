#!/bin/bash
# Exp 727: usage ./run727.sh WORKDIR (receives ap.txt, about 9 MB, and a11.bin; not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/mockf
cc -O2 -I ../../lib/primelab ap727.c -o "$1/ap727" -lm
s=$(date +%s)
"$1/ap727" 10400000 > "$1/ap.txt"
../../lib/primelab/mockf 10000 "$1" 11
python3 sha727.py "$1/ap.txt" "$1/a11.bin" 19320 200000 > out727.txt
echo "seconds $(( $(date +%s) - s ))" > time727.txt
