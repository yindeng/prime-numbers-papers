#!/bin/bash
# Exp 746: model values for n in [1e9, 1.1e9] at grid steps 0.005 (prediction) and 0.0025 (grid check).
# ./model746.sh WORKDIR  -> model746_005.txt, model746_0025.txt (about 40 minutes, 1.2 GB for the finer grid)
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -march=native -o "$W/cs746" cs746.c -lm
A="0.25 0.3 0.35 0.4 0.5 0.6 0.7 0.8"
"$W/cs746" 1e9 1.1e9 0.005 10000 $A > model746_005.txt &
for a in $A; do "$W/cs746" 1e9 1.1e9 0.0025 10000 $a > "$W/m0025_$a.txt" & while [ $(jobs -r | wc -l) -ge 4 ]; do sleep 5; done; done; wait
for a in $A; do cat "$W/m0025_$a.txt"; done > model746_0025.txt
