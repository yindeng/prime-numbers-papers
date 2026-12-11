"""Exp 497: the two-cumulant model of the gap variance at finite L (no expansion in 1/L):
  P(h) = exp(-h/L + (2 B(h) - h)/(2 L^2)),  E d = sum_{h>=1} P(h),  c_V^(2)(L) = 2 E d + 1 - 2L + ln L,
B(h) as in pairsum497.py (exact singular series, full-precision C2). As L -> infinity c_V^(2) -> -ln 2 pi; the
approach is slow (terms of order (ln L)^2 / L), and higher cumulants (not included) shift finite-L values by O(1)
amounts of the same order, so this model is a check of the limit, not a finite-height prediction.
Usage: python3 model497.py"""
import math, numpy as np
N = 200000; C2 = 0.66016181584686957
s = np.ones(N + 1, bool); s[:2] = False
for i in range(2, int(N**.5) + 1):
    if s[i]: s[i*i::i] = False
f = np.ones(N + 1)
for p in np.nonzero(s)[0][1:]: f[::p] *= (p - 1)/(p - 2)
S = np.zeros(N + 1); S[2::2] = 2*C2*f[2::2]
e = S - 1; e[0] = 0; d = np.arange(N + 1, dtype=float); E1 = np.cumsum(e); E2 = np.cumsum(d*e)
h = np.arange(1, N + 1); B = h*E1[h - 1] - E2[h - 1]
for L in [20, 30, 40, 70, 100, 200, 400, 1000, 2000]:
    if 40*L > N: break
    Ed = np.exp(-h/L + (2*B - h)/(2*L*L)).sum()
    print('L=%d c_V2=%.4f limit=%.4f' % (L, 2*Ed + 1 - 2*L + math.log(L), -math.log(2*math.pi)))
