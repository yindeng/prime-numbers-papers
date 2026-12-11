#!/bin/bash
# Exp 743: model predictions (written into pred743.txt before the sieve runs). ./model743.sh WORKDIR > model743.txt
set -e
W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/wd743" wd743.c -lm
for a in 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0; do
  "$W/wd743" 1 1e9 1.1e9 20 0.001 10000 $a > "$W/m1_$a.txt" &
  "$W/wd743" 3 3e9 3.1e9 20 0.001 10000 $a > "$W/m3_$a.txt" &
done
wait
for p in 1 3; do for a in 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0; do echo "$p $(cat "$W/m${p}_$a.txt")"; done; done
