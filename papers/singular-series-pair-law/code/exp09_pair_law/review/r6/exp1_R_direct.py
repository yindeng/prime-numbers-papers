#!/usr/bin/env python3
"""R6 experiment 1: direct evaluation of the reduced remainder R(H) of (mn:Rdef), delta = 1,
from the DEFINITION (products over all odd primes), independent of identity (**) and of all
code in exp9/tests.  Purpose: is R(H) -> 0 plausible at all (Theorem mn:thm)?

s_inf(h)   = prod_p g_p(h),            h not in {0,+-1}
M_x,inf(h) = prod_p (g_p(x) if p | h-x else gbar_p(x)),   h != x
R(H) = sum_{|h|<H, h notin Delta} w(h)(s-1) - sum_x sum_{h != x} w(h)(M_x - 1).
"""
import sys, math
import numpy as np

def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]

HMAX = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10 ** 6
PBIG = int(float(sys.argv[2])) if len(sys.argv) > 2 else 10 ** 8
N = HMAX + 2
P = primes_upto(max(PBIG, N + 1))
pp = P[P >= 5].astype(np.float64)
# base constants: products over p >= 5 up to PBIG (tail relative size ~ 4/(PBIG ln PBIG))
logB = np.sum(np.log1p(-4.0 / (pp - 2) ** 2))                     # prod G_p
# gbar_p(0) - 1 = -2/((p-2)(p-1)),  gbar_p(1) - 1 = -(p-4)/((p-2)^2 (p-1));  log1p avoids cancellation
logB0 = np.sum(np.log1p(-2.0 / ((pp - 2) * (pp - 1))))
logB1 = np.sum(np.log1p(-(pp - 4) / ((pp - 2) ** 2 * (pp - 1))))
lp = math.log(PBIG); tau = (1 / (PBIG * lp)) * (1 - 1 / lp + 2 / lp ** 2 - 6 / lp ** 3)   # sum_{p>PBIG} p^-2
logB -= 4 * tau; logB0 -= 2 * tau; logB1 -= tau                                     # tails of the products
B, B0, B1 = math.exp(logB), math.exp(logB0), math.exp(logB1)
print("B=%.12f B0=%.12f B1=%.12f  (primes to %g)" % (B, B0, B1, PBIG), flush=True)

f0 = np.ones(N + 1); f1 = np.ones(N + 1); m0 = np.ones(N + 1); m1 = np.ones(N + 1)
for p in P[(P >= 5) & (P <= N)]:
    p = int(p)
    f0[p::p] *= (p - 2) / (p - 4)
    f1[p::p] *= (p - 3) / (p - 4)
    m0[p::p] *= (p - 1) / (p - 3)
    m1[p::p] *= (p - 3) * (p - 1) / (p * p - 5 * p + 7)
idx = np.arange(N + 1)
three = (idx % 3 == 0)
S = np.zeros(N + 1); S[2:N] = 3.0 * B * three[2:N] * f0[2:N] * f1[1:N - 1] * f1[3:N + 1]   # s_inf(h), h>=2
M0 = 3.0 * B0 * three * m0                      # M_0(h), h>=1  (index h)
TH = 1.5 * B1 * (~three) * m1                   # theta_1(n) = M_1(1+n) = M_1(1-n), n>=1
del f0, f1, m0, m1

def R(H):
    h = np.arange(1, int(math.ceil(H)) + 2, dtype=np.float64)
    hi = h.astype(np.int64)
    w = np.clip(1 - h / H, 0, None)
    # main: 2 * sum_{h>=2}
    t_s = 2 * np.sum((w * (S[hi] - 1))[1:])
    t_0 = 2 * np.sum(w * (M0[hi] - 1))
    # model at x=1: sum_{n != 0} w(1+n)(theta(|n|)-1);  x=-1 gives the same by symmetry
    wp = np.clip(1 - np.abs(1 + h) / H, 0, None); wm = np.clip(1 - np.abs(1 - h) / H, 0, None)
    t_1 = np.sum((wp + wm) * (TH[hi] - 1))
    return t_s - t_0 - 2 * t_1, t_s, t_0, t_1

print("%12s %14s %12s %12s %12s   %s" % ("H", "R(H)", "sum_s", "sum_M0", "sum_M1", "R*H^0.5"))
Hs = []
x = 10.0
while x <= HMAX * 1.0001:
    for f in (1.0, 1.7, 3.1, 5.5):
        if x * f <= HMAX:
            Hs.append(x * f)
    x *= 10
Hs += [HMAX * 0.999, float(HMAX)]
for H in Hs:
    r, a, b, c = R(H)
    print("%12.1f %14.8f %12.5f %12.5f %12.5f   %8.4f" % (H, r, a, b, c, r * H ** 0.5), flush=True)

# dense sampling: 40 values of H per decade, max and rms of |R| per decade
if len(sys.argv) > 3 and sys.argv[3] == "dense":
    print("decade            max|R|      rms R    (40 log-spaced non-integer H per decade)")
    lo = 3
    while 10.0 ** lo < HMAX:
        hi = min(lo + 1, math.log10(HMAX))
        vals = [R(10 ** (lo + (hi - lo) * (i + 0.37) / 40))[0] for i in range(40)]
        print("1e%d..%.3g   %10.5f %10.5f" % (lo, 10 ** hi, max(abs(v) for v in vals), (sum(v * v for v in vals) / len(vals)) ** 0.5), flush=True)
        lo += 1
