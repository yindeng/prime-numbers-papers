#!/bin/bash
# Exp 746: ./run746.sh WORKDIR (receives the ps746 binary). Counts for n in [1e9, 1.1e9]; about 1 minute, 160 MB.
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/ps746" ps746.c -lm
s=$(date +%s); "$W/ps746" 1000000000 1100000000 0.25 0.3 0.35 0.4 0.5 0.6 0.7 0.8 > out746.txt; echo "seconds $(( $(date +%s) - s ))" > time746.txt
