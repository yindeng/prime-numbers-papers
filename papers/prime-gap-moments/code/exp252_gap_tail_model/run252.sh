#!/bin/bash
# Exp 252 census: four windows [10^h, 10^h + 10^11), 10 sub-windows, 4 threads.
set -e
BIN=${BIN:-./census252}
[ -x "$BIN" ] || gcc -O3 -march=native -pthread -o "$BIN" census252.c -lm
for h in 11 12 13 14; do
  s=$(date +%s); "$BIN" $((10**h)) 100000000000 10 4 > census252_h$h.txt; e=$(date +%s)
  echo "h=$h $((e-s)) s" >> census252_times.txt
done
