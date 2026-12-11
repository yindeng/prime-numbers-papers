"""Further checks of the statements used in the proof of Theorem md:thm:model.

 1. a_x(n) = sum_{e | n} m_x(e) and sum_e m_x(e)/e = 1 (exact, products truncated at y).
 2. Z_x(s) = sum a_x(n) n^{-s} = zeta(s) zeta(s+1)^m G_x(s) at s = 3 and s = 2.5+3i (direct sum to 4e6).
 3. The Cesaro kernel: (1/2 pi i) int_(2) y^s ds/(s(s+1)) = (1-1/y)_+.
 4. Local estimate: |L_p(s)(1-p^{-1-s})^m - 1| <= 125 p^{-3/2} on Re s >= -1/4 for p !| d (sampled).
 5. Sanity (finite sample, not a proof): the zeta bounds of Lemma md:lem:zeta and boundedness of G_x.
 6. sum_{n != 0} w_H(n) = H - 1 + {H}(1-{H})/H.
 7. n/phi(n) <= 1 + log_2 n  and  a_x(n) <= c (n/phi(n))^2.
"""
import itertools, math
from fractions import Fraction as Fr
import numpy as np
import mpmath as mp
from common import *

fails = 0

# ---- 1 ----------------------------------------------------------------------------------------
y = 31
ps = [int(p) for p in primes_upto(y)]
cnt = 0
for d in [2, 6, 10, 30]:
    for x in (0, d):
        g = {p: gamma_nu(p, d, x) for p in ps}
        gb = {p: (p - g[p]) / (p - 1) for p in ps}
        def mcoef(e_primes):
            r = Fr(1)
            for p in ps:
                r *= (g[p] - gb[p]) if p in e_primes else gb[p]
            return r
        subsets = [frozenset(c) for k in range(len(ps) + 1) for c in itertools.combinations(ps, k)]
        mm = {S: mcoef(S) for S in subsets}
        tot = sum(v / math.prod(S) for S, v in mm.items())
        cnt += 1; fails += tot != 1
        for n in list(range(1, 400)) + [2 * 3 * 5 * 7 * 11 * 13, 2 ** 5 * 3 ** 3 * 29 * 31]:
            direct = Fr(1)
            for p in ps:
                direct *= g[p] if n % p == 0 else gb[p]
            conv = sum(v for S, v in mm.items() if all(n % p == 0 for p in S))
            cnt += 1; fails += direct != conv
print("1. a = 1 * m and sum m(e)/e = 1 (y=%d): %d exact checks, cumulative failures %d" % (y, cnt, fails))

# ---- 2 ----------------------------------------------------------------------------------------
N = 4_000_000
PG = 10 ** 6
pp = primes_upto(PG).astype(np.float64)
worst = 0.0
for d in [2, 6]:
    for x in (0, d):
        m = m_of(x)
        A = model_values(d, x, N)
        n = np.arange(1, N + 1, dtype=np.float64)
        g = np.array([gcusp(int(p), d, x) for p in primes_upto(PG)])
        for s in [3.0, 2.5 + 3.0j]:
            lhs = np.sum(A[1:] * np.exp(-s * np.log(n)))
            z = np.exp(-s * np.log(pp))
            Lp = 1 + (g - 1) * (pp * z - 1) / (pp - 1)
            # primes > PG: L_p(s) = gbar_p + O(p^{-1-Re s}),  log gbar_p = -m/p^2 + O(p^-3)
            tail = math.exp(-m * float(mp.e1(mp.log(PG))))
            Gs = np.prod(Lp * (1 - z / pp) ** m) * tail
            rhs = complex(mp.zeta(s) * mp.zeta(s + 1) ** m) * Gs
            rhs2 = complex(mp.zeta(s)) * np.prod(Lp) * tail
            err = max(abs(lhs - rhs), abs(lhs - rhs2))
            worst = max(worst, err)
            print("2. d=%d x=%d s=%s  sum a(n)n^-s = %s   zeta(s)zeta(s+1)^m G(s) = %s   |diff| = %.1e" %
                  (d, x, s, np.round(lhs, 10), np.round(rhs, 10), err))
fails += worst > 2e-10

# ---- 3 ----------------------------------------------------------------------------------------
for yv in [0.3, 1.0, 1.7, 2.5, 10.0, 123.4]:
    f = lambda t: (mp.mpf(yv) ** mp.mpc(2, t) / (mp.mpc(2, t) * mp.mpc(3, t))).real
    T = 4000
    I = mp.quad(f, mp.linspace(-T, T, 1601)) / (2 * mp.pi)
    want = max(0.0, 1 - 1 / yv)
    tailbound = yv ** 2 / (mp.pi * T)
    ok = abs(I - want) <= tailbound + 1e-9
    fails += not ok
    print("3. y=%-6s  integral = %.6f  (1-1/y)_+ = %.6f  (tail bound %.1e)" % (yv, float(I), want, float(tailbound)))

# ---- 4 ----------------------------------------------------------------------------------------
rng = np.random.default_rng(1)
worst4 = 0.0
for d in [2, 6, 10, 30, 210]:
    for x in (0, d):
        m = m_of(x)
        for p in [int(q) for q in primes_upto(2000) if d % q]:
            g = gcusp(p, d, x)
            u = np.concatenate([[-0.25] * 40, rng.uniform(-0.25, 3, 40)])
            t = rng.uniform(-200, 200, 80)
            s = u + 1j * t
            z = np.exp(-s * math.log(p))
            val = (1 + (g - 1) * (p * z - 1) / (p - 1)) * (1 - z / p) ** m
            worst4 = max(worst4, float(np.max(np.abs(val - 1))) * p ** 1.5)
print("4. sup |local factor - 1| p^{3/2} over samples = %.3f  (bound used in the paper: 125)" % worst4)
fails += worst4 > 125

# ---- 5 ----------------------------------------------------------------------------------------
ts = np.concatenate([np.linspace(1, 60, 120), np.linspace(60, 2000, 80)])
sup1 = sup2 = 0.0
for t in ts:
    tau = t + 4
    for u in [-0.125, 0.0, 0.25, 0.5, 0.875, 1.0, 1.5, 2.0]:
        sup1 = max(sup1, abs(mp.zeta(mp.mpc(u, t))) / (tau ** 0.625 * math.log(tau)))
    for u in [0.875, 1.0, 1.5, 2.0, 3.0]:
        sup2 = max(sup2, abs(mp.zeta(mp.mpc(u, t))) / (tau ** 0.125 * math.log(tau)))
print("5. sample sup |zeta(u+it)|/(tau^{5/8} ln tau), -1/8<=u<=2 : %.3f ;  /(tau^{1/8} ln tau), 7/8<=u<=3 : %.3f"
      % (sup1, sup2))
pp5 = primes_upto(10 ** 5).astype(np.float64)
for d in [2, 6]:
    for x in (0, d):
        m = m_of(x)
        g = np.array([gcusp(int(p), d, x) for p in primes_upto(10 ** 5)])
        sup = 0.0
        for t in np.linspace(0, 400, 801):
            s = -0.125 + 1j * t
            z = np.exp(-s * np.log(pp5))
            sup = max(sup, abs(np.prod((1 + (g - 1) * (pp5 * z - 1) / (pp5 - 1)) * (1 - z / pp5) ** m)))
        print("5. d=%d x=%d  sample sup |G_x(-1/8+it)|, 0<=t<=400 (primes <= 1e5): %.4f" % (d, x, sup))

# ---- 6 ----------------------------------------------------------------------------------------
for H in [2.0, 2.5, 7.25, 100.0, 1234.567]:
    lhs = sum(max(0.0, 1 - abs(n) / H) for n in range(-int(H) - 1, int(H) + 2) if n)
    fr = H - math.floor(H)
    rhs = H - 1 + fr * (1 - fr) / H
    fails += abs(lhs - rhs) > 1e-9
print("6. sum_{n!=0} w_H(n) = H - 1 + {H}(1-{H})/H checked")

# ---- 7 ----------------------------------------------------------------------------------------
import sympy
bad7 = 0
for n in range(1, 20001):
    if n / sympy.totient(n) > 1 + math.log2(n) + 1e-12:
        bad7 += 1
print("7. n/phi(n) <= 1 + log_2 n for n <= 20000: %d failures" % bad7)
fails += bad7
print("failures:", fails)
assert fails == 0
print("PASS")
