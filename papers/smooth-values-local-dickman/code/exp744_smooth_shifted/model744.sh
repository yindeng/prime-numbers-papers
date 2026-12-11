#!/bin/bash
# Exp 744: model predictions with lib wdickman (poly 2, shifted primes). ./model744.sh > model744.txt
set -e; cd "$(dirname "$0")"
make -s -C ../../lib primelab/wdickman
for a in 0.15 0.2 0.25 0.3 0.4 0.5 0.6 0.7 0.8 0.9; do ../../lib/primelab/wdickman 2 3e9 3.2e9 20 0.001 10000 $a > m744_$a.tmp & done
wait
cat $(ls m744_*.tmp | sort -t_ -k2 -g); rm -f m744_*.tmp
