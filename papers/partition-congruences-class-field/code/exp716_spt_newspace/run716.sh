#!/bin/bash
# Exp 716. D = scratch dir. Makes spt/p mod l to n = 2.2e7 for the 13 fresh primes (four parallel sptmod jobs), then runs
# module716.py, newspace716.py (on lmfdb/) and grade716.py.
set -e
D=${1:-/tmp/s716}; mkdir -p $D/b; H=$(cd $(dirname "$0"); pwd); make -s -C $H/../../lib primelab/sptmod; S=$H/../../lib/primelab/sptmod
for L in 79,83,89 97,101,103 107,109,113 127,131,137,139; do
  ( t=$SECONDS; $S 22000000 $D/b $L > /dev/null; echo "sptmod $L wall $((SECONDS-t)) s" >> $H/time716.txt ) &
done
wait
F=79,83,89,97,101,103,107,109,113,127,131,137,139
t=$SECONDS; python3 $H/module716.py $D/b $F > $H/out716_module.txt; echo "module716 wall $((SECONDS-t)) s" >> $H/time716.txt
python3 $H/newspace716.py $H/lmfdb $F > $H/out716_lmfdb.txt
python3 $H/grade716.py $H/out716_module.txt $H/out716_lmfdb.txt > $H/grade716.txt
