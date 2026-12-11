"""Exp 129 P3/P4: exact enumeration of M_{z,conj z} (zmeas129.c, n = 40..100, extrapolated in 1/n) against V*_{z,conj z}.
usage: python3 p3_129.py <dir with lam_{re}_{im}_n{n}.txt>  -> p3_129_out.txt"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from series129 import Vstar

NS = [40, 60, 80, 100]
ZS = [(0.5, 0.5), (0, 1), (0.75, 0.25), (1, 0.5)]


def cdf(d, re, im, n):
    P = [float(l.split()[1]) for l in open(os.path.join(d, f'lam_{re}_{im}_n{n}.txt')) if not l.startswith('total')]
    return np.concatenate([[0.0], np.cumsum(P)])


def Fn(C, n, s):
    x = s * n; i = int(np.floor(x)); fr = x - i
    return C[n] if i >= n else C[i] * (1 - fr) + C[i + 1] * fr


print(provenance_line())
inv = 1 / np.array(NS, float)
p3 = p4 = True
for re, im in ZS:
    z = complex(re, im); Cs = {n: cdf(sys.argv[1], re, im, n) for n in NS}
    print(f'z={z}:')
    beyond = False
    for th in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95]:
        F = np.array([Fn(Cs[n], n, 1 - th) for n in NS])
        F3 = np.linalg.lstsq(np.vstack([np.ones(4), inv, inv ** 2]).T, F, rcond=None)[0][0]
        F2 = np.linalg.lstsq(np.vstack([np.ones(3), inv[1:]]).T, F[1:], rcond=None)[0][0]
        V = float(Vstar(z, z.conjugate(), th).real); d = abs(V - F3); spread = abs(F3 - F2)
        if th <= 0.5:
            p3 &= d <= spread + 1e-3
        elif d > 1e-3:
            beyond = True
        print(f'   theta={th:4.2f}  F_enum={F3:.6f} (+-{spread:.1e})  V*={V:.6f}  diff={V - F3:+.2e}')
    p4 &= beyond
print('P3:', p3, ' P4:', p4)
