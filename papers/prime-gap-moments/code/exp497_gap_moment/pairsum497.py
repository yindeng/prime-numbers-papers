"""Exp 497: the weighted pair sum B(h) = sum_{d=1}^{h-1} (h - d)(S(d) - 1), S(d) = 2 C2 prod_{p | d, p > 2} (p-1)/(p-2) for
even d, 0 for odd d, C2 = 0.66016181584686957 (twin-prime constant, full precision: a truncated product shifts B/h by
about (C2 error) h / 2). Prints (B(h) + h ln h / 2)/h against b = (2 - gamma - ln 2 pi)/2 = -0.207546.
Usage: python3 pairsum497.py [N]"""
import sys, math, numpy as np
N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6
C2 = 0.66016181584686957
s = np.ones(N + 1, bool); s[:2] = False
for i in range(2, int(N**.5) + 1):
    if s[i]: s[i*i::i] = False
f = np.ones(N + 1)
for p in np.nonzero(s)[0][1:]: f[::p] *= (p - 1)/(p - 2)
S = np.zeros(N + 1); S[2::2] = 2*C2*f[2::2]
e = S - 1; e[0] = 0; d = np.arange(N + 1, dtype=float); E1 = np.cumsum(e); E2 = np.cumsum(d*e)
b = 0.5*(2 - 0.5772156649015329 - math.log(2*math.pi))
for h in [100, 300, 1000, 3000, 10**4, 3*10**4, 10**5, 3*10**5, 10**6]:
    if h > N: break
    B = h*E1[h - 1] - E2[h - 1]; print('h=%d (B+h ln h/2)/h=%.5f b=%.5f' % (h, (B + 0.5*h*math.log(h))/h, b))
