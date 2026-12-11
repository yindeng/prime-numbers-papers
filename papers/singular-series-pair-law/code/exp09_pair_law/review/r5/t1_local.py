# Referee R5: independent check of Lemma md:lem:local, Cor md:cor:red, and the exact identity of main6.
from fractions import Fraction as Fr
from sympy import primerange
import math, random

def nu(S, p): return len({s % p for s in S})
def gam(p, h, d):
    return Fr(p - nu({0, d, h, h + d}, p), p) / Fr(p - nu({0, d}, p), p) ** 2
def gam_formula(p, h, d):
    if p == 2: return Fr(2) if h % 2 == 0 else Fr(0)
    if d % p == 0:
        return Fr(p, p - 1) if h % p == 0 else Fr(p * (p - 2), (p - 1) ** 2)
    if h % p == 0: return Fr(p, p - 2)
    if (h - d) % p == 0 or (h + d) % p == 0: return Fr(p * (p - 3), (p - 2) ** 2)
    return Fr(p * (p - 4), (p - 2) ** 2)
def g_red(p, h, delta):   # setup.tex (rs:local),(rs:gp)
    if delta % p: G, a, b = Fr(p * (p - 4), (p - 2) ** 2), Fr(2, p - 4), Fr(1, p - 4)
    else: G, a, b = Fr(p * (p - 2), (p - 1) ** 2), Fr(1, p - 2), Fr(0)
    return G * (1 + a * (h % p == 0) + b * ((h - delta) % p == 0) + b * ((h + delta) % p == 0))

bad = 0
for d in range(2, 62, 2):
    for p in primerange(2, 60):
        for h in range(-2 * p, 2 * p + 1):
            g = gam(p, h, d)
            if g != gam_formula(p, h, d): bad += 1; print("formula mismatch", d, p, h)
            if not (0 <= g <= p): bad += 1; print("range", d, p, h)
            if p > 2 and gam(p, 2 * h, d) != g_red(p, h, d // 2): bad += 1; print("(iv) mismatch", d, p, h)
        # mean one and gbar>=0 at cusps
        for x in (0, d, -d):
            gb = (p - gam(p, x, d)) / (p - 1)
            assert gb >= 0
            assert (gam(p, x, d) + (p - 1) * gb) / p == 1
        assert sum(gam(p, c, d) for c in range(p)) == p
print("local factor mismatches:", bad)

# exact identity R_D(H) = 2 R(H/2) - 2(Ev-Od), with all Euler products truncated at p<=P (identity is local).
def RD_and_R(d, H, P):
    primes = list(primerange(2, P + 1)); delta = d // 2
    w = lambda h, HH: max(Fr(0), 1 - abs(Fr(h)) / HH)
    cus = (0, d, -d)
    def sD(h):
        r = Fr(1)
        for p in primes: r *= gam(p, h, d)
        return r
    def MD(x, h):
        r = Fr(1)
        for p in primes:
            g = gam(p, x, d)
            r *= g if (h - x) % p == 0 else (p - g) / (p - 1)
        return r
    def sinf(h):
        r = Fr(1)
        for p in primes[1:]: r *= g_red(p, h, delta)
        return r
    def Minf(x, h):
        r = Fr(1)
        for p in primes[1:]:
            g = g_red(p, x, delta)
            r *= g if (h - x) % p == 0 else (p - g) / (p - 1)
        return r
    N = math.ceil(H) + 1
    RD = Fr(0)
    for h in range(-N, N + 1):
        if abs(h) >= H: continue
        if h not in cus: RD += w(h, H) * (sD(h) - 1)
        for x in cus:
            if h != x: RD -= w(h, H) * (MD(x, h) - 1)
    H2 = H / 2; R = Fr(0)
    for h in range(-N, N + 1):
        if abs(h) >= H2: continue
        if h not in (0, delta, -delta): R += w(h, H2) * (sinf(h) - 1)
        for x in (0, delta, -delta):
            if h != x: R -= w(h, H2) * (Minf(x, h) - 1)
    Ev = sum(w(h, H) for h in range(-N, N + 1) if h % 2 == 0)
    Od = sum(w(h, H) for h in range(-N, N + 1) if h % 2)
    return RD, R, Ev, Od

random.seed(1)
worst = 0
for d in (2, 4, 6, 10, 12, 30):
    for H in [Fr(2), Fr(5, 2), Fr(3), Fr(7, 2), Fr(17, 3), Fr(40), Fr(81, 2), Fr(1001, 13), Fr(random.randint(200, 900), 7)]:
        RD, R, Ev, Od = RD_and_R(d, H, 23)
        assert RD == 2 * R - 2 * (Ev - Od), (d, H)
        worst = max(worst, abs(Ev - Od) * H)
        assert 0 <= (Ev - Od) * H <= 1
print("identity R_D(H)=2R(H/2)-2(Ev-Od) exact (rational arithmetic, p<=23); max H*(Ev-Od) =", float(worst))
# range of H*(Ev-Od) for many real H
mx, mn = -1, 1
for k in range(1, 40000):
    H = 0.01 * k + 0.003
    N = int(H) + 2
    s = sum(max(0, 1 - abs(h) / H) * (1 if h % 2 == 0 else -1) for h in range(-N, N + 1))
    mx = max(mx, s * H); mn = min(mn, s * H)
print("H*(Ev-Od) over H in (0,400): min %.6f max %.6f" % (mn, mx))
