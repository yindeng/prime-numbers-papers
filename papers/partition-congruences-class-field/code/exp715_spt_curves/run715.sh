#!/bin/bash
# Exp 715. D = scratch dir. Needs D/b with spt/p bins to 2.2e7 for l = 11..47 (exp 714's run714.sh makes them) and makes
# 53, 59, 61, 67, 71, 73 (two sptmod jobs, about 32 min each).
set -e
D=${1:-/tmp/s715}; mkdir -p $D/b; H=$(dirname "$0"); make -s -C $H/../../lib primelab/sptmod; S=$H/../../lib/primelab/sptmod
( t=$SECONDS; $S 22000000 $D/b 53,59,61; echo "sptmod A wall $((SECONDS-t)) s" ) &
( t=$SECONDS; $S 22000000 $D/b 67,71,73; echo "sptmod B wall $((SECONDS-t)) s" ) &
wait
t=$SECONDS; python3 $H/hecke715.py $D/b 11,17,19,29,31,37 29 1000 > $H/out715_P1.txt; echo "P1 wall $((SECONDS-t)) s"
python3 $H/hecke715.py $D/b 41,43,53,59,61,67,71,73 5 23 > $H/out715_new.txt
python3 $H/grade715.py $H/out715_P1.txt $H/out715_new.txt > $H/grade715.txt
