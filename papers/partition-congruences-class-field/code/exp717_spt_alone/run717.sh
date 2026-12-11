#!/bin/bash
# Exp 717. B = directory with sptmod bins spt<l>.bin to n = 2.2e7 for the fresh primes (exp 715's run715.sh for 53-73,
# exp 716's run716.sh for 79-139). Seconds to minutes.
set -e
B=$1; H=$(cd $(dirname "$0"); pwd); J=$(ls $H/lmfdb6/l6_*.json | paste -sd,)
F=53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139
t=$SECONDS; PYTHONPATH=$H/../../lib python3 $H/spt717.py $B $H/lmfdb6l $J $F > $H/out717.txt
echo "spt717 wall $((SECONDS-t)) s" > $H/time717.txt
python3 $H/grade717.py $H/out717.txt > $H/grade717.txt
