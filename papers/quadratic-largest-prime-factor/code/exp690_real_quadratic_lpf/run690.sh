#!/bin/bash
# Exp 690 registered runs (sequential; memory up to about 3.4 GB each). Times go to time690.txt.
set -e
r() { TIMEFORMAT="$1 %R s"; { time ./lpf690 $2 $3 $4 $5 > out690_$1.txt; } 2>> time690.txt; }
: > time690.txt
r m2_T1 0 -2 100000000 200000000
r m2_T2 0 -2 1000000000 1100000000
r nm1_T1 1 -1 100000000 200000000
r nm1_T2 1 -1 1000000000 1100000000
r p1_T2 0 1 1000000000 1100000000
r p1_T3 0 1 2000000000 2100000000
