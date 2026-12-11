"""Exp 501: exact checks of the 2^k - 1 derivation (pred501.txt). Integer vectors, no modular reduction
(entries stay small: |x_L| <= 2^L is far below 2^63 for L <= 23).
Usage: python3 check501.py > check501_out.txt"""
import os, sys, time
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line


def step(x, a):
    """x -> x M_a: carry c goes to c >> 1 (bit 0) and (a + c) >> 1 (bit 1), both with sign (-1)^c."""
    c = np.arange(a); w = np.where(c & 1, -1, 1) * x
    y = np.zeros(a, dtype=np.int64)
    np.add.at(y, c >> 1, w); np.add.at(y, (a + c) >> 1, w)
    return y


def formula_A(k, L):
    a = 2 ** k - 1; v = np.zeros(a, dtype=np.int64); v[0] = 1
    n = np.arange(1, 2 ** L, dtype=np.int64)
    v2 = np.log2(n & -n).astype(np.int64)
    np.add.at(v, n * 2 ** (k - L) - 1, np.where((L + 1 + v2) % 2 == 0, 1, -1))
    return v


def main():
    print('#', provenance_line()); sys.stdout.flush()
    for k in range(2, 23):
        t = time.time(); a = 2 ** k - 1
        X = [np.zeros(a, dtype=np.int64)]; X[0][0] = 1
        for _ in range(k + 1): X.append(step(X[-1], a))
        okA = all(np.array_equal(formula_A(k, L), X[L]) for L in range(1, k + 1))
        e = (-1) ** (k + 1)
        rhs = 2 * X[k] - X[0] + e * (X[1] - X[0]) + 2 * sum((-1) ** (k + j) * (X[j] - X[0]) for j in range(1, k))
        okB = np.array_equal(X[k + 1], rhs)
        rank = np.linalg.matrix_rank(np.array(X[:k + 1], dtype=float)) if k <= 14 else None
        print('CHECK k=%d a=%d (A) all L<=k: %s  (B): %s  rank(x_0..x_k)=%s (%.1fs)' % (k, a, okA, okB, rank, time.time() - t))
        sys.stdout.flush()
    z = sp.Symbol('z'); bad = []
    for k in range(2, 201):
        e = (-1) ** (k + 1)
        rec = z ** (k + 1) - (2 * z ** k + e * z + 2 * sum((-1) ** (k + j) * z ** j for j in range(1, k))
                              - (1 + e + 2 * sum((-1) ** (k + j) for j in range(1, k))))
        G = sp.div(z ** (k + 1) + (-1) ** k * (z + 2), z + 1, z)
        assert G[1] == 0
        if sp.expand(rec - (z - 1) * G[0]) != 0: bad.append(k)
    print('POLY (C) identity k=2..200: failures %s' % bad)


if __name__ == '__main__':
    main()
