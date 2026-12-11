#!/bin/bash
# Exp 712 registered runs (pred712.txt). Data to $SCR (not committed): h712.bin 64 MB, sptmod bins 16 MB per file.
set -e
SCR=${SCR:-/tmp/exp712}; mkdir -p $SCR/b
LIB=$(cd ../../lib && pwd); make -s -C "$LIB" primelab/sptmod
gcc -O2 -fopenmp -o $SCR/h712 h712.c
[ -f $SCR/h712.bin ] || $SCR/h712 16000000 $SCR/h712.bin
[ -f $SCR/b/spt47.bin ] || "$LIB/primelab/sptmod" 16000000 $SCR/b 17,19,23,29,31,37,41,43,47
[ -f $SCR/b/spt13.bin ] || "$LIB/primelab/sptmod" 16000000 $SCR/b 5,7,13
S0=$(date +%s)
python3 cls712.py $SCR/h712.bin $SCR/b 5,7,13,17,19,23,29,31,37,41,43,47 0:12000000,12000000:16000000 4 > out712.txt
echo "cls712 wall $(( $(date +%s) - S0 )) s" >> time712.txt
python3 grade712.py out712.txt > grade712.txt
