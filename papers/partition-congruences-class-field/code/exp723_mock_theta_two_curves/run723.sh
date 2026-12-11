#!/bin/bash
# Exp 723: usage ./run723.sh WORKDIR (receives ap1.txt, ap2.txt, a19.bin; not committed)
set -e
cd "$(dirname "$0")"
make -s -C ../../lib primelab/ecap primelab/mockf
s=$(date +%s)
../../lib/primelab/ecap 0 1 1 20 -32 1000000 > "$1/ap1.txt" &
../../lib/primelab/ecap 1 0 1 -2 -1 1000000 > "$1/ap2.txt" &
wait
../../lib/primelab/mockf 1000 "$1" 19
python3 l723.py "$1/ap1.txt" "$1/ap2.txt" "$1/a19.bin" 4001 100000 > out723.txt
echo "seconds $(( $(date +%s) - s ))" > time723.txt
