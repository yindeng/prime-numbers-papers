"""Exp 211: sawtooth prediction of C_d(E) = sum_{d<e<=E} F(d, e) from the e-variable alone (exploration).
Only q | e terms (all primes of q divide e): H(q) = K4 prod(a4 - 1) - 2 K3 prod(a3 - 1) over l | q (l > z), with
a4 = s(2,4)/s(4,4), a3 = s(2,3)/s(3,3) for l not dividing d, and s(1,4)/s(2,4), s(1,3)/s(2,3) for l | d.
Even e = 2j, q odd: count of j in (d/2, E/2] with q | j minus its mean (E-d)/(2q): ~0 for q <= d/2 (random phase),
-1/2 + d/(2q) for d/2 < q <= E/2, -(E-d)/(2q) for q > E/2.  C_pred = -16 S2small(d)^2 * sum_q H(q) dev(q).
Usage: python3 predict211.py Z X D1,D2,... E1,E2,..."""
import sys, math
import numpy as np
sys.path.insert(0, '../../lib')
from primelab.sieve import primes_upto
from primelab.paracount import generic_logs

def s(l, nu, n): return (1 - nu / l) / (1 - 1 / l) ** n

def Htab(z, d, X):
    G = {k: math.exp(v) for k, v in generic_logs(z).items()}
    K4, K3 = G['G4L'], G['G3L']
    h4 = np.ones(X + 1); h3 = np.ones(X + 1)
    for l in primes_upto(X):
        l = int(l)
        if l <= z: h4[::l] = 0; h3[::l] = 0; continue
        if d % l == 0:
            K4 *= s(l, 2, 4) / s(l, 4, 4); K3 *= s(l, 2, 3) / s(l, 3, 3)
            a4, a3 = s(l, 1, 4) / s(l, 2, 4), s(l, 1, 3) / s(l, 2, 3)
        else:
            a4, a3 = s(l, 2, 4) / s(l, 4, 4), s(l, 2, 3) / s(l, 3, 3)
        h4[::l] *= a4 - 1; h3[::l] *= a3 - 1
        if l * l <= X: h4[::l * l] = 0; h3[::l * l] = 0
    H = K4 * h4 - 2 * K3 * h3; H[0] = 0; H[1] = 0
    return H

def S2small(d, z):
    v = s(3, 1, 2) if d % 3 == 0 else s(3, 2, 2)
    for l in primes_upto(z)[2:]:
        l = int(l); v *= s(l, 1, 2) if d % l == 0 else s(l, 2, 2)
    return v

if __name__ == '__main__':
    z, X = int(sys.argv[1]), int(float(sys.argv[2]))
    ds = [int(x) for x in sys.argv[3].split(',')]; Es = [int(float(x)) for x in sys.argv[4].split(',')]
    q = np.arange(X + 1, dtype=float)
    for d in ds:
        H = Htab(z, d, X); pref = -16 * S2small(d, z) ** 2
        row = []
        for E in Es:
            dev = np.where(q <= d / 2, 0.0, np.where(q <= E / 2, -0.5 + d / (2 * np.maximum(q, 1)), -(E - d) / (2 * np.maximum(q, 1))))
            row.append(pref * (H * dev).sum())
        print(f'z={z} d={d:8d}: ' + ' '.join(f'{v:+8.3f}' for v in row), flush=True)
