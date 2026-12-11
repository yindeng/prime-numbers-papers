"""Brute-force checks: Proposition 1 (variance identity + Fourier side), Corollary 2's factor T,
section 4.2 (alpha_p, beta_p, CRT formula, H/Q cancellation)."""
import numpy as np, math, itertools, random
from fractions import Fraction as Fr
from common import primes_upto


def nu(p, E): return len({e % p for e in E})
def gam(p, h, D):
    return Fr(p - nu(p, set(D) | {d + h for d in D}), p) / Fr(p - nu(p, D), p) ** 2

# ---------- Proposition 1 ----------
for D, y, H in (((0, 2), 11, 7), ((0, 2), 13, 40), ((0, 2, 6), 13, 9), ((0, 4, 6), 11, 30), ((0, 2), 7, 500)):
    ps = [int(p) for p in primes_upto(y)]
    Pm = math.prod(ps)
    n = np.arange(Pm)
    ok = np.ones(Pm, dtype=bool)
    for d in D:
        for p in ps:
            ok &= ((n + d) % p != 0)
    c = np.concatenate(([0], np.cumsum(np.tile(ok, H // Pm + 2).astype(np.int64))))
    Xn = c[n + H] - c[n]                      # X(n) = #{j in [n,n+H): ...}
    var = Fr(int(np.sum(Xn.astype(object) ** 2)), Pm) - Fr(int(Xn.sum()), Pm) ** 2
    delta = math.prod(Fr(p - nu(p, D), p) for p in ps)
    lhs = var / (delta ** 2 * H)
    rhs = sum(Fr(H - abs(h), H) * (math.prod(gam(p, h, D) for p in ps) - 1) for h in range(-H + 1, H))
    # Fourier side
    w = ok / float(delta)
    What = np.abs(np.fft.fft(w) / Pm) ** 2
    a = np.arange(1, Pm)
    th = a / Pm
    Phi = (np.sin(np.pi * H * th) / np.sin(np.pi * th)) ** 2 / H
    four = float(np.sum(What[1:] * Phi))
    # product formula for W at a random a
    a0 = random.randrange(1, Pm)
    prodW = 1.0
    for p in ps:
        wp = np.array([0.0 if any((r + d) % p == 0 for d in D) else 1 / (1 - nu(p, D) / p) for r in range(p)])
        ap = (a0 * pow(Pm // p, -1, p)) % p      # a0/Pm = sum a_p/p mod 1
        prodW *= abs(np.sum(wp * np.exp(-2j * np.pi * ap * np.arange(p) / p)) / p) ** 2
    print("Prop1 D=%s y=%d H=%d: Var/(delta^2 H)=%s  sum=%s  equal=%s  Fourier=%.10f (exact %.10f)  W(a0): fft %.3e prod %.3e"
          % (D, y, H, lhs if lhs.denominator < 10**6 else float(lhs), rhs if rhs.denominator < 10**6 else float(rhs), lhs == rhs, four, float(lhs), What[a0], prodW))

# ---------- Corollary 2: s_D(h) = T s^{(y)}(h) for |h|<H, h not in Delta, y = H+diam ----------
D = (0, 2, 6); H = 200; y = H + 6
big = [int(p) for p in primes_upto(200000)]
k = len(D)
bad = 0
for h in range(-H + 1, H):
    if h in {a - b for a in D for b in D}: continue
    for p in big:
        if p > y and nu(p, set(D) | {d + h for d in D}) != 2 * k: bad += 1
print("Cor2: number of (h,p), |h|<H, p in (y,2e5], with a collision: %d (claim 0)" % bad)
# and that y cannot be lowered to H in general: p in (H-1, H+diam] dividing some h-h0
D = (0, 2); H = 30
viol = [(h, p) for h in range(-H + 1, H) if h not in (0, 2, -2) for p in big if H <= p <= H + 2 and nu(p, {0, 2, h, h + 2}) != 4]
print("      with y=H-1 instead: collisions at", viol[:4])

# ---------- section 4.2 ----------
okab = True
for d in (2, 4, 6, 10, 30):
    for p in (3, 5, 7, 11, 13, 101):
        if (2 * d) % p == 0: continue
        al = Fr(2 * p, (p - 2) ** 2); be = Fr(p, (p - 2) ** 2)
        psi = lambda n: (1 if n % p == 0 else 0) - Fr(1, p)
        for h in range(p):
            if gam(p, h, (0, d)) != 1 + al * psi(h) + be * (psi(h - d) + psi(h + d)):
                okab = False; print("  alpha/beta formula FAILS at p=%d d=%d h=%d" % (p, d, h))
print("4.2: gamma_p = 1+alpha psi(h)+beta(psi(h-d)+psi(h+d)) for all p not dividing 2d tested (incl. p=3): %s" % okab)
# does it fail for p | d or p=2?
for d, p in ((6, 3), (10, 5), (2, 2)):
    al = Fr(2 * p, (p - 2) ** 2) if p != 2 else None
    if al is None: print("  p=2: formula undefined (p-2=0)"); continue
    be = Fr(p, (p - 2) ** 2); psi = lambda n: (1 if n % p == 0 else 0) - Fr(1, p)
    print("  p=%d | d=%d: formula holds? %s" % (p, d, all(gam(p, h, (0, d)) == 1 + al * psi(h) + be * (psi(h - d) + psi(h + d)) for h in range(p))))
# CRT formula
random.seed(1); okc = True
for _ in range(2000):
    e = random.sample([5, 7, 11, 13, 17, 19, 23, 29, 31, 35, 77, 143, 1, 1, 1], 3)
    e1, e2, e3 = e
    if math.gcd(e1, e2) > 1 or math.gcd(e1, e3) > 1 or math.gcd(e2, e3) > 1: continue
    d = random.choice([2, 4, 6, 8])
    Q = e1 * e2 * e3
    c = next(c for c in range(Q) if c % e1 == 0 and (c - d) % e2 == 0 and (c + d) % e3 == 0)
    rhs = d * (Fr(pow(e1 * e3, -1, e2) if e2 > 1 else 0, e2) - Fr(pow(e1 * e2, -1, e3) if e3 > 1 else 0, e3))
    if (Fr(c, Q) - rhs) % 1 != 0: okc = False
print("4.2: CRT formula c/Q = d(inv(e1e3)/e2 - inv(e1e2)/e3) mod 1: %s" % okc)
# local identity behind 'the H/Q terms cancel against -1': generic*(1 + (a_p+2 b_p)/p) = 1
print("4.2: generic_p*(1+(a_p+2b_p)/p)=1 with a_p=2/(p-4), b_p=1/(p-4):",
      all(Fr(p * (p - 4), (p - 2) ** 2) * (1 + (Fr(2, p - 4) + 2 * Fr(1, p - 4)) / p) == 1 for p in (5, 7, 11, 13, 101)))
# Weil thresholds at the two named points (exponents of u,v,e2,e3)
for name, (a, b, c, e) in (("u=v=H^.2,e2=e3=H^.3", (.2, .2, .3, .3)), ("symmetric", (.25, .25, .25, .25))):
    print("4.2 %s: u-sum needs %.3f > %.3f ; v-sum %.3f > %.3f ; e2-sum %.3f > %.3f ; e3-sum %.3f > %.3f"
          % (name, a, (c + e) / 2, b, (c + e) / 2, c, (a + b + e) / 2, e, (a + b + c) / 2))
