#!/bin/bash
# Exp 744: ./run744.sh WORKDIR (receives the pm744 binary). About 2.6 GB of memory, a minute or two.
set -e; W=$(realpath "$1"); cd "$(dirname "$0")"
gcc -O2 -o "$W/pm744" pm744.c -lm
s=$(date +%s); "$W/pm744" 3000000000 3200000000 > out744.txt; echo "seconds $(( $(date +%s) - s ))" > time744.txt
