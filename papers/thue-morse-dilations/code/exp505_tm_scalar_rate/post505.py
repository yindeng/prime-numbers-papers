"""Exp 505 post hoc: growth of |S(L)| from the slope of the running max of log|S| between L = 20k and 40k,
which removes the constant prefactor that biases |S(L)|^(1/L); also the registered S4 statistic at the
endpoint L = 40k exactly (scal505.py reported the max over [35k, 40k] instead; review fix). python3 post505.py > post505_out.txt"""
import numpy as np
from scal505 import sums
for k in range(3, 9):
    for sgn in (1, -1):
        a = 2 ** k + sgn; S = sums(a, 40 * k + 1)
        F = [1] + [0] * (k - 1) + [-1, 2] if sgn == 1 else np.polydiv(np.array([1] + [0] * (k - 1) + [(-1) ** k, 2 * (-1) ** k], float), [1, 1])[0]
        r = max(abs(np.roots(F)))
        def peak(L0): return max(np.log(abs(float(S[j]))) for j in range(L0 - 2 * k, L0 + 1) if S[j] != 0)
        g = np.exp((peak(40 * k) - peak(20 * k)) / (20 * k))
        e = abs(S[40 * k]) ** (1.0 / (40 * k)) if S[40 * k] != 0 else float('nan')
        print('POST k=%d a=%d r_k=%.6f slope estimate=%.6f rel diff=%+.5f | registered S4 endpoint |S(40k)|^(1/40k)=%.6f rel diff=%+.4f within 1%%: %s' % (
            k, a, r, g, g / r - 1, e, e / r - 1, abs(e / r - 1) < 0.01))
