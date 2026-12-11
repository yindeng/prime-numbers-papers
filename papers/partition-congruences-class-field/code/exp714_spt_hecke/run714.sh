#!/bin/bash
# Exp 714. Regenerates spt/p mod l to n = 2.2e7 with lib sptmod (about 30 min on 2 jobs), then runs the test.
set -e
D=${1:-/tmp/s714}; mkdir -p $D/b; H=$(dirname "$0"); make -s -C $H/../../lib primelab/sptmod
S=$H/../../lib/primelab/sptmod
( t=$SECONDS; $S 22000000 $D/b 11,17,19,23,29; echo "sptmod A wall $((SECONDS-t)) s" ) &
( t=$SECONDS; $S 22000000 $D/b 31,37,41,43,47; echo "sptmod B wall $((SECONDS-t)) s" ) &
wait
python3 $H/hecke714.py $D/b 17,19,29,31,37,23,41,43,47 16000000:22000000 > $H/out714_fresh.txt
python3 $H/hecke714.py $D/b 11 0:22000000 > $H/out714_l11.txt
python3 $H/grade714.py $H/out714_fresh.txt $H/out714_l11.txt > $H/grade714.txt
