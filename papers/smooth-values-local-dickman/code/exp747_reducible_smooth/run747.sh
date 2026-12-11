#!/bin/bash
# Exp 747: ./run747.sh WORKDIR (receives the ps747 binary). Counts for n in [1e9, 1.1e9]; about 1 GB, 1-2 minutes.
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/ps747" ps747.c -lm
s=$(date +%s); "$W/ps747" 1000000000 1100000000 0.3 0.4 0.5 0.6 0.7 0.8 0.9 1.0 > out747.txt; echo "seconds $(( $(date +%s) - s ))" > time747.txt
