#!/bin/bash
# Exp 719. B = dir with spt/p bins for 41, 43 (run714.sh) and 61, 73 (run715.sh). W = scratch. a_p to 10^6 for 8 curves
# (lib ecap, about 15 min on 4 cores), then two719.py per l (minutes), then grade719.py.
set -e
B=$1; W=${2:-/tmp/w719}; H=$(cd $(dirname "$0"); pwd); mkdir -p $W; make -s -C $H/../../lib primelab/ecap; E=$H/../../lib/primelab/ecap
t=$SECONDS
run() { l=$1; $E $2 1000000 > $W/f$l.txt; $E $3 1000000 > $W/g$l.txt; python3 $H/two719.py $W/f$l.txt $W/g$l.txt $l 100000 $B > $H/out719_l$l.txt; }
run 41 "1 0 0 -29 -51" "1 0 0 -175 -27847" & run 43 "1 0 0 159 1737" "1 0 0 -2 0" &
run 61 "1 0 0 -5 33" "1 0 0 -205 -1147" & run 73 "1 0 0 -13 -19" "1 0 0 -938 -9564" &
wait; echo "wall $((SECONDS-t)) s" > $H/time719.txt
python3 $H/grade719.py $H/out719_l41.txt $H/out719_l43.txt $H/out719_l61.txt $H/out719_l73.txt > $H/grade719.txt
