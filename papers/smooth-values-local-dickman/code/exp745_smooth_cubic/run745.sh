#!/bin/bash
# Exp 745: ./run745.sh WORKDIR (receives the pc745 binary). Sieve n in [2e7, 4e7) for both cubics; about 320 MB each.
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/pc745" pc745.c -lm
s=$(date +%s); for P in 4 5; do "$W/pc745" $P 20000000 40000000 > out745_$P.txt; done; echo "seconds $(( $(date +%s) - s ))" > time745.txt
