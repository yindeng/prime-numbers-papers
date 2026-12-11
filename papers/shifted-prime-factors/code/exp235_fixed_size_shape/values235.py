"""Exp 235: tabulate model, convolution law and baselines per height; with data files, grade the predictions.
usage: python3 values235.py [data]      (reads model235_h*.txt, theory235.txt; with 'data', data235_h*.txt)"""
import sys, math
import numpy as np

HS = [12, 14, 16, 18]
K = 48
th = np.loadtxt('theory235.txt', comments='#')
t, u = th[:, 1], th[:, 2]
RINF = 1.90890364


def load(fn):
    cols = np.zeros((6, K))
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        a = line.split(); k = int(a[1])
        for i, v in enumerate(a[2:]): cols[i, k] += float(v)
    return cols


def moments(p):
    k = np.arange(K); s = p.sum(); m = (k * p).sum() / s
    v = ((k - m) ** 2 * p).sum() / s; sk = ((k - m) ** 3 * p).sum() / s / v ** 1.5
    return m, v, sk


data = len(sys.argv) > 1 and sys.argv[1] == 'data'
for h in HS:
    mod = load(f'model235_h{h}.txt')
    M, Mw, B, Bw = mod[0], mod[1], mod[2], mod[3]
    T = np.convolve(B, t)[:K]; U = np.convolve(Bw, u)[:K]
    L = math.log(math.log(10 ** h))
    if data:
        dat = load(f'data235_h{h}.txt'); P, Pw = dat[4], dat[5]
    print(f'\n## p in (1e{h}, 1e{h} + 2e9]:  loglog x = {L:.4f}')
    for name, mm in [('model', M), ('random odd (base)', B)] + ([('data', P)] if data else []):
        m, v, sk = moments(mm)
        print(f'   Omega {name:18s} total {mm.sum():14.1f}  mean {m:.5f}  var {v:.5f}  skew {sk:+.4f}')
    print(f'   mean shift model - base = {moments(M)[0] - moments(B)[0]:.5f}  (limit sum c = 0.37506)')
    print('   k   M (model)      base           R=M/base  T~/base  T~/M-1   M_{k+1}/M_k  base_{k+1}/base_k' + ('   P (data)   z      P/base' if data else ''))
    for k in range(1, K - 1):
        if M[k] < 1: continue
        s = f'  {k:2d} {M[k]:13.1f} {B[k]:14.1f}  {M[k]/B[k]:7.4f}  {T[k]/B[k]:7.4f}  {T[k]/M[k]-1:+.4f}   {M[k+1]/M[k]:.4f}       {B[k+1]/B[k]:.4f}'
        if data:
            z = (P[k] - M[k]) / math.sqrt(M[k])
            s += f'  {P[k]:11.0f} {z:+6.2f}  {P[k]/B[k]:.4f}'
        print(s)
    print('   omega:  k  Mw  baseW  U~/Mw-1' + ('  Pw  z' if data else ''))
    for k in range(1, K):
        if Mw[k] < 1: continue
        s = f'    {k:2d} {Mw[k]:13.1f} {Bw[k]:14.1f}  {U[k]/Mw[k]-1:+.4f}'
        if data: s += f'  {Pw[k]:11.0f} {(Pw[k]-Mw[k])/math.sqrt(Mw[k]):+6.2f}'
        print(s)
