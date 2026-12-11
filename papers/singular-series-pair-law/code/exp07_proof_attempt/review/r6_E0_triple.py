"""D={0,2,6}: check Theorem 3(4)'s product formula for E_0(s) at complex s, three ways.
 (A) E_0 from the definition in Thm 3(1): prod_p local_p(s) (1-p^{-1-s})^k, gamma_p(0) by brute-force nu_p
 (B) (1/S(D)) prod_p (1+t_p)^k (1-nu_p t_p),  S(D) from its own definition
 (C) Dirichlet series sum_n M_0(n) n^{-s}/(zeta(s) zeta(1+s)^k) with M_0 from the definition in 3.2 (Re s = 2.5)."""
import numpy as np, mpmath as mp, time
from common import primes_upto

mp.mp.dps = 25
t0 = time.time()
D = (0, 2, 6); k = len(D)
X = 10**7
P = primes_upto(X)
Pf = P.astype(float); lnP = np.log(Pf)
nu = np.array([len({d % int(p) for d in D}) for p in P[:10]] + [k] * (len(P) - 10), dtype=float)
assert all(len({d % int(p) for d in D}) == k for p in P[10:2000])
print("nu_p for p=2,3,5,7:", nu[:4])


def tail(F):
    lx = mp.log(X)
    return complex(mp.quad(lambda u: F(mp.e ** u) * mp.e ** u / u, [lx, lx + 2, lx + 6, lx + 15, lx + 40, lx + 120]))


# S(D)
lnS = float(np.sum(np.log1p(-nu / Pf) - k * np.log1p(-1 / Pf))) + tail(lambda t: mp.log1p(-k / t) - k * mp.log1p(-1 / t)).real
SD = np.exp(lnS)
print("S({0,2,6}) = %.12f   (literature value for prime triplets 2.858248596)" % SD)


def EA(s):
    x = np.exp(-s * lnP)
    gm1 = (nu / Pf) / (1 - nu / Pf)          # gamma_p(0)-1 = 1/(1-nu/p) - 1
    lg = np.log1p(gm1 * (Pf * x - 1) / (Pf - 1)) + k * np.log1p(-x / Pf)
    sm = mp.mpc(s)
    F = lambda t: mp.log1p((k / (t - k)) * (t * t ** (-sm) - 1) / (t - 1)) + k * mp.log1p(-t ** (-sm) / t)
    return np.exp(complex(np.sum(lg)) + tail(F))


def EB(s):
    x = np.exp(-s * lnP)
    t_ = (1 - x) / (Pf - 1)
    lg = k * np.log1p(t_) + np.log1p(-nu * t_)
    sm = mp.mpc(s)
    def F(t):
        tt = (1 - t ** (-sm)) / (t - 1)
        return k * mp.log1p(tt) + mp.log1p(-k * tt)
    return np.exp(complex(np.sum(lg)) + tail(F)) / SD


for s in (0.3 + 0.7j, -0.2 + 1.5j, 2.5 + 1.0j):
    a, b = EA(s), EB(s)
    print("s=%s  E_0 def(A) = %.12f%+.12fj   formula(B) = %.12f%+.12fj   |A-B| = %.2e" % (s, a.real, a.imag, b.real, b.imag, abs(a - b)))

# (C) Dirichlet series, literal model
N = 6 * 10**6
n6 = N // 6 + 1
g = 1 / (1 - nu / Pf)
gb = (Pf - g) / (Pf - 1)
print("gbar_2, gbar_3, gbar_5:", gb[:3])
lnGB = float(np.sum(np.log(gb[2:]))) + tail(lambda t: mp.log1p(-(k / (t - k)) / (t - 1))).real   # gbar-1 = -(g-1)/(p-1)
M6 = np.full(n6, g[0] * g[1] * np.exp(lnGB))
for j in range(2, len(P)):
    p = int(P[j])
    if p >= n6: break
    M6[0::p] *= g[j] / gb[j]
# literal spot check
def M_def(n, pmax=20000):
    v = 1.0
    for j in range(len(P)):
        p = int(P[j])
        if p > pmax: break
        v *= g[j] if n % p == 0 else gb[j]
    return v
for n in (6, 30, 210, 5, 7 * 6):
    print("  n=%4d  M_0 sieve %.8f  literal(p<=2e4) %.8f" % (n, M6[n // 6] if n % 6 == 0 else 0.0, M_def(n)))
s = 2.5 + 1.0j
n = 6.0 * np.arange(1, n6)
Zs = complex(np.sum(M6[1:] * np.exp(-s * np.log(n))))
Zs_tail = (N ** (1 - s)) / (s - 1)     # mean value of M_0 is 1
EC = (Zs + Zs_tail) / (complex(mp.zeta(s)) * complex(mp.zeta(1 + s)) ** k)
a, b = EA(s), EB(s)
print("s=%s: (C) Dirichlet series/zeta factors = %.10f%+.10fj ; (A) %.10f%+.10fj ; (B) %.10f%+.10fj ; |C-B| = %.2e" % (s, EC.real, EC.imag, a.real, a.imag, b.real, b.imag, abs(EC - b)))
print("t=%.1f" % (time.time() - t0))
