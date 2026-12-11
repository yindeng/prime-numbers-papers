#!/bin/bash
# Exp 745: model predictions with lib wdickman (poly 4 = n^3+2, poly 5 = n^3-3n+1) for n in [2e7, 4e7).
# ./model745.sh > model745.txt  (about 15 minutes on 12 cores)
set -e; cd "$(dirname "$0")"
make -s -C ../../lib primelab/wdickman
for P in 4 5; do for a in 0.5 0.6 0.7 0.8 0.9 1.0; do ../../lib/primelab/wdickman $P 2e7 4e7 20 0.001 10000 $a > m745_${P}_$a.tmp & done; done; wait
for P in 4 5; do for a in 0.5 0.6 0.7 0.8 0.9 1.0; do sed "s/^/$P /" m745_${P}_$a.tmp; done; done; rm -f m745_*.tmp
