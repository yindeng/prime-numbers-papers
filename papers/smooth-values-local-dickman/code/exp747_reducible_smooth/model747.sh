#!/bin/bash
# Exp 747: model values for n in [1e9, 1.1e9], grid 0.005 (prediction) and 0.0025 (check). ./model747.sh WORKDIR
# -> model747_005.txt, model747_0025.txt. The joint column uses the twin-type constant 4C_2; column 7 is the raw
# (unnormalised) density, whose plateau (a > 1) gives the model's own constant (= 4C_2) with no data fit.
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -march=native -o "$W/cr747" cr747.c -lm
A="0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0"
for g in 0.005 0.0025; do
  for a in $A; do "$W/cr747" 1e9 1.1e9 $g 10000 $a > "$W/m${g}_$a.txt" & while [ $(jobs -r | wc -l) -ge 3 ]; do sleep 5; done; done; wait
  for a in $A; do cat "$W/m${g}_$a.txt"; done > "model747_g${g}.txt"
done
