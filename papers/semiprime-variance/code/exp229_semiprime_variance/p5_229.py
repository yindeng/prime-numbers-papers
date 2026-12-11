"""Exp 229 P5 (exploratory): set B windows H = 2^20..2^25 against the single-L one-swap values of pred229_P5.txt.
usage: python3 p5_229.py <data dir>   (same statistic as ana229.runB: cubic detrend over [2^34, 2^35), 20 groups)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

d = sys.argv[1]
print(provenance_line())
pred = {int(l.split()[0]): [float(v) for v in l.split()[6:10]] for l in open('pred229_P5.txt') if l[0].isdigit()}
tot = [int(v) for v in open(os.path.join(d, 'B.tot.txt')).read().split()]
EXP27 = {22: (0.301, 0.429, 0.410, 0.430), 25: (0.200, 0.346, 0.350, 0.336)}
print(' i  theta     M  k   V_meas            V_onesw   meas-pred  dev/sig   (exp 27 data)')
for i in range(20, 26):
    H = 2 ** i
    W = np.fromfile(os.path.join(d, f'B.Y{H}.bin'), dtype=np.uint32).reshape(-1, 4).astype(float)
    M = len(W); x = (np.arange(M) + 0.5) / M; A = np.vstack([x ** j for j in range(4)]).T
    for k in range(4):
        mean = tot[1 + k] / tot[0]
        res = W[:, k] - A @ np.linalg.lstsq(A, W[:, k], rcond=None)[0]; r2 = res ** 2
        V = r2.sum() / (M - 4) / (H * mean)
        g = np.array([b.mean() for b in np.array_split(r2, 20)]) / (H * mean); s = g.std(ddof=1) / np.sqrt(20)
        e27 = f'  ({EXP27[i][k]})' if i in EXP27 else ''
        print(f'{i:2d} {i / 34:6.3f} {M:5d}  {k + 1}  {V:.4f} +- {s:.4f}   {pred[i][k]:.4f}   {V - pred[i][k]:+.4f}   {(V - pred[i][k]) / s:+6.2f}{e27}')
