#!/bin/bash
# Exp 743: sieve the fresh ranges with exp 658's and exp 685's programs (run unchanged). ./run743.sh WORKDIR
# Memory: about 4.4 GB for the n^2+n+1 run (byte sieve to 3.1e9 plus 12 bytes per n). A few minutes in all.
set -e
W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/lpf658" ../exp658_largest_factor/lpf658.c -lm
gcc -O2 -o "$W/lpf685" ../exp685_quadratic_largest_factor/lpf685.c -lm
s=$(date +%s)
"$W/lpf658" 1000000000 1100000000 > out743_1.txt
"$W/lpf685" 3000000000 3100000000 > out743_3.txt
echo "seconds $(( $(date +%s) - s ))" > time743.txt
