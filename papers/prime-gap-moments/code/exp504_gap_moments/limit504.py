"""Exp 504: check the two-cumulant limit for every moment of prime gaps.
Claim: E g^k = k! L^k [1 - ((k-1)/(2L)) (ln L + ln 2pi + H_{k-1} - 1) + o(1/L)].
Define e_k(L) = (1 - E g^k/(k! L^k)) * 2L/(k-1) - ln L; claim e_k -> ln 2pi + H_{k-1} - 1.
Two cumulants with the smooth pair sum B(h) = -h ln h/2 + b h, sums over h <= 60 L (as limit499.py)."""
import math
import numpy as np
from primelab import provenance_line
b = (2 - 0.5772156649015329 - math.log(2*math.pi))/2
print(provenance_line())
H = lambda n: sum(1/i for i in range(1, n + 1))
print('# limits e_k: ' + ' '.join('k=%d %.5f' % (k, math.log(2*math.pi) + H(k - 1) - 1) for k in (2, 3, 4, 5)))
for L in [30, 100, 1e3, 1e4, 1e5, 1e6]:
    h = np.arange(1, int(60*L) + 1, dtype=float); u = 1/L
    B = -0.5*h*np.log(h) + b*h
    c2 = (2*B - h)*u*u
    P0 = np.exp(-h*u + c2/2)
    out = []
    for k in (2, 3, 4, 5):
        D2 = (h + 1)**k - 2*h**k + (h - 1)**k
        m = L*(1 + np.sum(D2*P0))/(math.factorial(k)*L**k)
        out.append((1 - m)*2*L/(k - 1) - math.log(L))
    print('L=%g ' % L + ' '.join('e%d=%.5f' % (k, e) for k, e in zip((2, 3, 4, 5), out)))
