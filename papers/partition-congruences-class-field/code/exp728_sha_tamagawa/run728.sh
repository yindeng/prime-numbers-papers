#!/bin/bash
# Exp 728: usage ./run728.sh WORKDIR (receives the a_p files, not committed)
set -e
cd "$(dirname "$0")"
cc -O2 -I ../../lib/primelab ap728.c -o "$1/ap728" -lm
s=$(date +%s)
"$1/ap728" -1296 11664 -2 -3 4700000 > "$1/ap37.txt"
"$1/ap728" -7155 219726 -1 1 15600000 > "$1/ap66.txt"
python3 sha728.py 37a "$1/ap37.txt" 52001 120000 > out728_37a.txt &
python3 sha728.py 66a "$1/ap66.txt" 200001 300000 > out728_66a.txt
wait
echo "seconds $(( $(date +%s) - s ))" > time728.txt
