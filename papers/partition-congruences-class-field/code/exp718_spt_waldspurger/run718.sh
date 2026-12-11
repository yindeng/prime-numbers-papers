#!/bin/bash
# Exp 718. B = directory with spt<l>.bin, p<l>.bin to n = 2.2e7 (exp 714's run714.sh). a_p to 10^6 for six curves (parallel),
# then lval718.py per l, then grade718.py.
set -e
B=$1; H=$(cd $(dirname "$0"); pwd); W=${2:-/tmp/w718}; mkdir -p $W; gcc -O2 -o $W/ap718 $H/ap718.c
declare -A C=([11]="1 0 0 -45 81" [17]="1 0 0 -114 -396" [19]="1 0 0 -8 0" [29]="1 0 0 -1 137" [31]="1 0 0 15 9" [37]="1 0 0 2 -4")
t=$SECONDS
for l in 11 17 19 29 31 37; do ( $W/ap718 ${C[$l]} 1000000 > $W/ap$l.txt; PYTHONPATH=$H/../../lib python3 $H/lval718.py $W/ap$l.txt $l 1 100000 $B > $H/out718_l$l.txt ) & done
wait; echo "wall $((SECONDS-t)) s" > $H/time718.txt
python3 $H/grade718.py $H/out718_l*.txt > $H/grade718.txt
