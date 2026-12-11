"""Exp 236: grade P1-P4 of pred236.txt.  usage: python3 grade236.py > grade236.txt"""
import math
import numpy as np
from ana236 import HS, NB, CS, hist, dens, provable_part

K, DK = 0.736541, 0.534
for h in HS:
    x0 = 10 ** h; Lx = math.log(x0)
    M = hist(f'model236_h{h}.txt', 0); B = hist(f'model236_h{h}.txt', 1); D = hist(f'data236_h{h}.txt', 2); N = D.sum()
    z = [(dens(D, c) - dens(M, c)) / math.sqrt(dens(M, c) * (1 - dens(M, c)) / N) for c in CS]
    p1 = max(map(abs, z)) <= 4
    k2 = [(dens(D, c) - math.log(1 / c)) * Lx for c in (0.5, 0.6, 0.7, 0.8)]
    p2 = all(abs(v - K) <= 0.03 for v in k2)
    k3 = [(dens(B, c) - dens(D, c)) * Lx for c in (0.5, 0.6, 0.7, 0.8)]
    p3 = all(abs(v - DK) <= 0.05 for v in k3)
    # data mean of Omega(p+2) from the table part of the data file (column P_Omega)
    num = den = 0
    for line in open(f'data236_h{h}.txt'):
        if line.startswith('#') or line.startswith('L ') or not line.strip(): continue
        a = line.split(); num += int(a[1]) * int(a[6]); den += int(a[6])
    mean = num / den; A = provable_part(x0); d5 = dens(D, 0.5)
    p4 = abs(mean - A - d5) <= 0.002
    sd5 = math.sqrt(d5 * (1 - d5) / N)
    print(f'## 1e{h}  (N = {N:.0f} primes)')
    print(f'P1 {"pass" if p1 else "FAIL"}: {len(CS)} cutoffs, max|z| {max(map(abs, z)):.2f}, z = ' + ' '.join(f'{v:+.2f}' for v in z))
    print(f'P2 {"pass" if p2 else "FAIL"}: (delta - log(1/c)) log x at c = .5,.6,.7,.8: ' + ' '.join(f'{v:.4f}' for v in k2) + f'  (K = {K}; stat err ~ {sd5*Lx:.4f})')
    print(f'P3 {"pass" if p3 else "FAIL"}: (base - data) log x: ' + ' '.join(f'{v:.4f}' for v in k3) + f'  (0.534)')
    print(f'P4 {"pass" if p4 else "FAIL"}: mean Omega(p+2) {mean:.5f} = provable A {A:.5f} + open part {mean-A:.5f}; measured delta(1/2) {d5:.5f} +- {sd5:.5f} (diff {mean-A-d5:+.5f})')
    print(f'   bounds: delta(1/2) {d5:.4f} vs proven >= 0.5 (Goldfeld), conjectured log 2 = 0.6931;'
          f' delta(0.8) {dens(D,0.8):.4f} vs proven <= {-3.5*math.log(0.8):.4f} (Ding-Wang)')
