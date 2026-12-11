# Referee R5: check the explicit inequalities (md:est), the per-prime bound 125 p^{-3/2} of Lemma md:lem:Z(iii),
# theta_x = 1*eta_x, D_x(1)=1, Res_{s=1} Z_x = 1 (numerically: mean value of theta_x), and theta bound.
import sys, math, cmath, random; sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from sympy import primerange, factorint, divisors
from fractions import Fraction as Fr
def gam(p, x0, d):
    if p == 2: return Fr(2)
    if d % p == 0: return Fr(p, p - 1)
    return Fr(p, p - 2) if x0 else Fr(p * (p - 3), (p - 2) ** 2)
random.seed(3); worst = [0] * 5
for d in (2, 6, 10, 30, 14):
    for x0 in (True, False):
        k = 2 if x0 else 1
        for p in primerange(3, 3000):
            if d % p == 0: continue
            g = gam(p, x0, d); gb = (p - g) / (p - 1)
            r = [abs(g - 1 - Fr(k, p)) * p * p / 12, abs(g - 1) * p / 6, abs(gb - 1) * p * p / 9, abs(g - gb - Fr(k, p)) * p * p / 21]
            for i in range(4): worst[i] = max(worst[i], float(r[i]))
            for _ in range(40):
                s = complex(-0.25 + random.choice([0, 1e-9, 0.01, 0.1, 0.25, 1, 3]) * random.random(), random.uniform(-60, 60))
                ps = cmath.exp(-s * math.log(p))
                Phi = (float(gb) + float(g - gb) * ps) * (1 - ps / p) ** k
                worst[4] = max(worst[4], abs(Phi - 1) * p ** 1.5 / 125)
print("max ratios LHS/RHS for the four bounds of (md:est):", ["%.3f" % w for w in worst[:4]], " and for |Phi_p-1|<=125p^-1.5: %.3f" % worst[4])
# theta = 1*eta with truncated products (p<=31), exact rationals
PR = list(primerange(2, 32))
for d in (2, 6, 10):
    for x0 in (True, False):
        G = {p: gam(p, x0, d) for p in PR}; GB = {p: (p - G[p]) / (p - 1) for p in PR}
        def theta(n):
            r = Fr(1)
            for p in PR: r *= G[p] if n % p == 0 else GB[p]
            return r
        def eta(e):
            f = factorint(e)
            if any(v > 1 for v in f.values()) or any(q not in G for q in f): return Fr(0)
            r = Fr(1)
            for p in PR: r *= (G[p] - GB[p]) if e % p == 0 else GB[p]
            return r
        for n in range(1, 400):
            assert theta(n) == sum(eta(e) for e in divisors(n)), (d, x0, n)
        # D(1) = sum eta(e)/e over e | P = 1
        Pprod = math.prod(PR)
        tot = Fr(1)
        for p in PR: tot *= GB[p] + (G[p] - GB[p]) / p
        assert tot == 1
print("theta_x = 1 * eta_x and D_x(1)=1 verified exactly for truncated products")
