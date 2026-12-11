"""Exp 227: the derived first-order terms with the windows' count errors taken from 3000 zeta zeros (primelab.windowvar.E_zeros:
E_far = psi(N) - psi(N/2) - N/2, E_near = psi(N/2) - N/2) instead of the primes, against the measured lag and near terms at
the 41 N of derive227. Usage: python3 zeros227.py -> zeros227_out.txt"""
import os, sys, math, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.windowvar import E_zeros
from primelab.sieve import primes_upto
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
Z = 13; P = primes_upto(10 ** 7)[1:].astype(float); small = P[P <= Z]; big = P[P > Z]
C2 = float(np.exp(np.log1p(-1.0 / (P - 1) ** 2).sum())); Cz = float(np.prod(1 - 1.0 / (small - 1) ** 2)); Piz = float(np.prod(1 + 1.0 / ((small - 1) * (small - 2))))
A = float((1.0 / ((big - 2) * big * (big - 1))).sum()); B = float((1.0 / ((big - 1) * (big - 2))).sum()); dg = float((1.0 / (big * (big - 1) ** 2 * (big - 2) ** 2)).sum())
Kfar = 4 * C2 * Piz * 2 * (A + A * B - dg); Knear = 8 * Cz * Piz * float(np.expm1(np.log1p(1.0 / (big - 1) ** 3).sum()))
rows = []
for f in ('corr227_out_9N.txt', 'corr227_out.txt'):
    for line in open(os.path.join(HERE, f)):
        m = re.match(r'N=(\d+): far ([-+\d.]+), 4T1 ([-+\d.]+), lag ([-+\d.]+), near ([-+\d.]+), E_far ([-+\d.]+), E_near ([-+\d.]+)', line)
        if m: rows.append([float(v) for v in m.groups()])
a = np.array(rows); N = a[:, 0]; lag = a[:, 3]; near = a[:, 4]; s = np.sqrt(N / 2)
Ezf = np.array([E_zeros(n, 0.5, 1.0, gam) for n in N]); Ezn = np.array([E_zeros(n, 0.0, 0.5, gam) for n in N])
dN = N * (np.log(N) ** 2 - 2 * np.log(N) + 2 - math.pi ** 2 / 6); X = N / 4
lag1 = -2 / dN * Kfar * X * Ezf; near1 = -2 / dN * Knear * X * Ezn
out = [provenance_line(), f'{len(N)} N; E from {len(gam)} zeros: corr(E_zeros, E_primes) far {np.corrcoef(Ezf / s, a[:, 5])[0, 1]:+.3f}, near {np.corrcoef(Ezn / s, a[:, 6])[0, 1]:+.3f}']
for name, y, y1 in (('lag', lag, lag1), ('near', near, near1)):
    sl, ic = np.polyfit(y1, y, 1); res = y - y1; r = np.corrcoef(y, y1)[0, 1]
    out.append(f'  {name}: measured = {sl:+.3f} x derived(zeros) {ic:+.4f} (r = {r:+.3f}); measured - derived: mean {res.mean():+.4f}, sd {res.std(ddof=1):.4f} (sd of measured {y.std(ddof=1):.4f})')
tot = lag + near; tot1 = lag1 + near1; r = np.corrcoef(tot, tot1)[0, 1]; res = tot - tot1
out.append(f'  lag + near: r = {r:+.3f}; measured - derived(zeros): mean {res.mean():+.4f}, sd {res.std(ddof=1):.4f} (sd of measured {tot.std(ddof=1):.4f})')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'zeros227_out.txt'), 'w').write(txt + '\n')
