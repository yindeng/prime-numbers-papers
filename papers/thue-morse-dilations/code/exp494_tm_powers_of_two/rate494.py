"""Exp 494: effective log2 growth per bit of the carry automaton for t(n)t(an), a = 2^k +- 1 (pred494.txt).
Sparse power iteration from the start state (carry 0): both input bits b carry the sign (-1)^{c & 1} (a odd),
b = 0 -> carry c >> 1, b = 1 -> carry (a + c) >> 1. eff = log2 growth per step between steps L/2 and L.
python3 rate494.py kmin kmax  (L = 200 k)"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line


def eff(a, L):
    c = np.arange(a); s = np.where(c & 1, -1.0, 1.0); n0, n1 = c >> 1, (a + c) >> 1
    v = np.zeros(a); v[0] = 1.0; lg = 0.0; half = None
    for i in range(L):
        w = s * v
        v = np.bincount(n0, weights=w, minlength=a) + np.bincount(n1, weights=w, minlength=a)
        m = np.abs(v).max(); v /= m; lg += np.log2(m)
        if i == L // 2: half = lg
    return (lg - half) / (L - L // 2 - 1)


if __name__ == '__main__':
    print('#', provenance_line())
    for k in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        L = 200 * k
        for a in (2 ** k - 1, 2 ** k + 1):
            e = eff(a, L)
            print('RATE k=%d a=%d L=%d eff=%.5f k*eff=%.4f gamma=%.5f' % (k, a, L, e, k * e, e - 1))
            sys.stdout.flush()
