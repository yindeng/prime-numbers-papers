#!/bin/sh
# Exp 720 run. BINS: sptmod output to n = 2.2e7 (lib sptmod; exp 714/716 commands), dirs for l <= 73 and l >= 79.
B1=${1:?bindir l<=73}; B2=${2:?bindir l>=79}
J=lmfdb6/l6_000.json,lmfdb6/l6_100.json,lmfdb6/l6_200.json
python3 spt720.py "$B1" $J 11,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73 > out720.txt
python3 spt720.py "$B2" $J 79,83,89,97,101,103,107,109,113,127,131,137,139 >> out720.txt
python3 grade720.py out720.txt > grade720.txt
