"""Exp 496, post hoc: exact integer check of the hand derivation for a = 2^k + 1 (note, section "Why").
With u_j = sum_{i < 2^j} delta_{i 2^{k-j}} (j = 0..k) and w_j = sum_{i=1}^{2^{j+1}} (-1)^{i+1} delta_{i 2^{k-1-j}}
(j = 0..k-1), the claim is x_L = e_0 M^L equals u_L (L <= k), w_{L-k-1} (k < L <= 2k), and
x_{2k+1} = 2 x_{k+1} - 2 x_k - x_1 + 2 x_0, i.e. (z^k - 1)(z^{k+1} - z + 2) annihilates e_0.
Usage: python3 proof496.py > proof496_out.txt"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from kry496 import step

P = (1 << 61) - 1
print('#', provenance_line())
for k in range(2, 21):
    a = 2 ** k + 1
    X = [np.zeros(a, dtype=np.int64)]; X[0][0] = 1
    for _ in range(2 * k + 1): X.append(step(X[-1], a, P))
    X = [np.where(x > P // 2, x - P, x) for x in X]
    ok = True
    for j in range(k + 1):
        u = np.zeros(a, dtype=np.int64); u[np.arange(2 ** j) * 2 ** (k - j)] = 1; ok &= np.array_equal(X[j], u)
    for j in range(k):
        w = np.zeros(a, dtype=np.int64); i = np.arange(1, 2 ** (j + 1) + 1); w[i * 2 ** (k - 1 - j)] = np.where(i % 2 == 1, 1, -1)
        ok &= np.array_equal(X[k + 1 + j], w)
    rec = np.array_equal(X[2 * k + 1], 2 * X[k + 1] - 2 * X[k] - X[1] + 2 * X[0])
    print('PROOFCHECK k=%d a=%d u,w vectors match: %s  recurrence x_{2k+1} = 2x_{k+1} - 2x_k - x_1 + 2x_0: %s' % (k, a, ok, rec))
    sys.stdout.flush()
