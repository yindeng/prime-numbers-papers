#!/bin/bash
# Exp 713 registered runs. SCR holds data (not committed); H712 = exp 712's h(-N) file for n <= 1.6e7 (h712 16000000 OUT).
set -e
SCR=${SCR:-/tmp/exp713}; mkdir -p $SCR/b
LIB=$(cd ../../lib && pwd); make -s -C "$LIB" primelab/sptmod
gcc -O2 -fopenmp -o $SCR/h713 h713.c
S0=$(date +%s); [ -f $SCR/h713.bin ] || $SCR/h713 16000000 22000000 $SCR/h713.bin; echo "h713 (1.6e7, 2.2e7] wall $(( $(date +%s) - S0 )) s" >> time713.txt
S0=$(date +%s); [ -f $SCR/b/spt31.bin ] || "$LIB/primelab/sptmod" 22000000 $SCR/b 11,17,19,23,29,31; echo "sptmod 2.2e7 wall $(( $(date +%s) - S0 )) s" >> time713.txt
S0=$(date +%s)
python3 rel713.py $SCR/b 17,19,23,29,31 16000000:22000000 $SCR/h713.bin:16000000 > out713_A.txt
python3 rel713.py $SCR/b 11 0:22000000 $H712:-1 $SCR/h713.bin:16000000 > out713_B.txt
echo "rel713 wall $(( $(date +%s) - S0 )) s" >> time713.txt
python3 grade713.py > grade713.txt
