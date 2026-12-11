"""Exp 703: check spt703 against a direct count of spt(n) (number of smallest parts summed over the partitions of n)
for n <= 60 and against sympy's p(n) for n <= 2000. usage: check703.py (writes to ./chk703/)"""
import os, subprocess
from sympy import partition
from sympy.utilities.iterables import partitions
os.makedirs('chk703', exist_ok=True)
subprocess.run(['./spt703', '2000', 'chk703'], check=True)
bad = 0
for l in (5, 7, 11, 13):
    S = open(f'chk703/spt{l}.bin', 'rb').read(); P = open(f'chk703/p{l}.bin', 'rb').read()
    for n in range(1, 61):
        spt = sum(pp[min(pp)] for pp in partitions(n))
        bad += S[n] != spt % l
    for n in range(1, 2001): bad += P[n] != partition(n) % l
print(f"spt(n) mod 5, 7, 11, 13 for n <= 60 (direct count) and p(n) for n <= 2000 (sympy): {bad} mismatches")
