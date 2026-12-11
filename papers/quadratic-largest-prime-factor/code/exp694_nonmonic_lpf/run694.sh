#!/bin/bash
# Exp 694 registered runs (sequential; memory up to about 3.1 GB each). Times go to time694.txt.
set -e
: > time694.txt
for f in "2 0 1" "1 0 5" "2 2 3" "3 0 1"; do n=$(echo $f | tr ' ' '_')
  for T in "T1 100000000 200000000" "T2 1000000000 1100000000"; do set -- $T
    TIMEFORMAT="${n}_$1 %R s"; { time ./lpf694 $f $2 $3 > out694_${n}_$1.txt; } 2>> time694.txt
  done
done
