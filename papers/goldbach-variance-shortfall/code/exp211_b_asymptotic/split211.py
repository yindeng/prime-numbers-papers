"""Exp 211 exploration: which part of the centred bracket P4 - P3a - P3b + P2 drives the log^2 growth of its windowed
sum? d = 2 (no prime > z divides d), large-prime factors from Tables' tables (products over l > z dividing m).
Usage: python3 split211.py Z N2 D"""
import sys, math
import numpy as np
sys.path.insert(0, '../../lib')
from primelab.paracount import Tables
z, N2, d = int(sys.argv[1]), int(float(sys.argv[2])), int(sys.argv[3])
T = Tables(N2, z); A4, B4, A3, As, Bs = T.tabs; G = T.G
J = (N2 - d) // 2 - 2; j = np.arange(d // 2 + 1, J); im = j - d // 2; ip = j + d // 2
a = A4[j]; bm = B4[im]; bp = B4[ip]; a3 = A3[j]; m3 = A3[im]; p3 = A3[ip]
P4 = G['G4L'] * a * bm * bp; P3a = G['G3L'] * a3 * m3; P3b = G['G3L'] * a3 * p3; k2 = G['G2L']
pieces = {'bracket': P4 - P3a - P3b + k2, 'P4': P4, 'P3a': P3a, 'P3b': P3b,
          'A4(e)': a, 'A3(e)': a3, 'B4(e-d)': bm, 'A3(e-d)': m3, 'B4(e-d)B4(e+d)': bm * bp, 'A4(e)B4(e-d)': a * bm}
means = {'bracket': k2 * (k2 - 1), 'P4': k2 ** 2, 'P3a': k2, 'P3b': k2}
Es = [10 ** k for k in (3, 4, 5, 6, 7)] + [3 * 10 ** 7]
print(f'z={z} d={d}; windowed sums sum_(d<e<=E) (x - mean); mean = exact where known, else the sample mean over the full range')
for k, v in pieces.items():
    mu = means.get(k, v.mean()); c = np.cumsum(v - mu)
    print(f'{k:16s} mean {mu:.6f}: ' + ' '.join(f'{c[(E - d) // 2 - 1]:+10.3f}' if (E - d) // 2 - 1 < len(c) else '       nan' for E in Es))
