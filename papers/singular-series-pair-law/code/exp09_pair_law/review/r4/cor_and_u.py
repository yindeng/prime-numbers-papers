"""Referee R4.
(1) Corollary mn:cor: exact identity R_D(H) = 2 R(H/2) - 2 (Ev - Od), tested with all Euler products truncated at
    p <= y (the identity is prime-by-prime, so it holds for every y), d in {2,4,6,10,30}, real H.
(2) The chain for an inner variable u (type (W2)): Xi_u = sum_u b(u) E(c;Q) == sum_j sum_m k(m) Theta_u(j,m) + tail,
    with the phase e(j a1 ubar / r) of Lemma mn:lem:phase(iii)."""
import math, cmath
from math import gcd
PR = [p for p in range(2, 60) if all(p % d for d in range(2, int(p**.5)+1))]
def nu(S, p): return len({x % p for x in S})
def gam(p, h, d):   # local factor of s_D(h), D = {0,d}
    return (1 - nu({0, d, h, h+d}, p)/p)/(1 - nu({0, d}, p)/p)**2
def sD(h, d, primes):
    r = 1.0
    for p in primes: r *= gam(p, h, d)
    return r
def Mx(h, x, d, primes):
    r = 1.0
    for p in primes:
        g = gam(p, x, d)
        r *= g if (h-x) % p == 0 else (p-g)/(p-1)
    return r
def w(h, H): return max(0.0, 1-abs(h)/H)
def Rgen(H, d, primes):
    cusps = [0, d, -d]; R = 0.0
    for h in range(-int(H)-1, int(H)+2):
        if w(h, H) == 0: continue
        if h not in cusps: R += w(h, H)*(sD(h, d, primes)-1)
        for x in cusps:
            if h != x: R -= w(h, H)*(Mx(h, x, d, primes)-1)
    return R
def Rred(H, delta, primes):   # reduced remainder: odd primes only, local factor g_p of (rs:gp) = gamma_p for the set {0,delta}
    return Rgen(H, delta, [p for p in primes if p != 2])
print("(1) R_D(H) vs 2R(H/2) - 2(Ev-Od), products over p <= 59")
for d in (2, 4, 6, 10, 30):
    for H in (97.0, 150.5, 301.25):
        lhs = Rgen(H, d, PR)
        Ev = sum(w(h, H) for h in range(-400, 401) if h % 2 == 0); Od = sum(w(h, H) for h in range(-400, 401) if h % 2)
        rhs = 2*Rred(H/2, d//2, PR) - 2*(Ev-Od)
        print("   d=%2d H=%7.2f  R_D=%+.10f  2R(H/2)-2(Ev-Od)=%+.10f  diff %.1e   (Ev-Od)*H = %.4f" % (d, H, lhs, rhs, lhs-rhs, (Ev-Od)*H))

# ---- (2)
def factor(n):
    f = {}; d = 2
    while d*d <= n:
        while n % d == 0: f[d] = f.get(d, 0)+1; n //= d
        d += 1
    if n > 1: f[n] = f.get(n, 0)+1
    return f
def crt(pairs):
    x, M = 0, 1
    for r, m in pairs:
        if m == 1: continue
        x += M*(((r-x)*pow(M, -1, m)) % m); M *= m
    return x % M
def run_u(delta, d1, v, e2, e3, U1, U2, H, J):
    def b(n):
        if n % 2 == 0 or gcd(n, delta) > 1: return 0.0
        f = factor(n)
        if any(e > 1 for e in f.values()): return 0.0
        r = 1.0
        for p in f: r /= (p-4)
        return r
    def k(m):
        r = 1.0
        for p, e in factor(m).items():
            bp = 0.0 if (p == 2 or delta % p == 0) else 1.0/(p-4)
            if e == 1: r *= bp-1.0/p
            elif e == 2: r *= -bp/p
            else: return 0.0
        return r
    def E(c, Q):
        c %= Q; t = 0.0; h = c
        while h < H: t += 1-h/H; h += Q
        h = c-Q
        while h > -H: t += 1+h/H; h -= Q
        return t-H/Q
    r = e2*e3; o = v*r
    xi = 0.0; sb = 0.0; Qmax = 0
    for u in range(U1, U2):
        bu = b(u)
        if bu == 0 or gcd(u, o) > 1: continue
        Q = d1*u*v*r; c = crt([(0, d1*u*v), (delta % e2, e2), ((-delta) % e3, e3)])
        xi += bu*E(c, Q); sb += abs(bu); Qmax = max(Qmax, Q)
    dv = pow(d1*v, -1, r)
    a1 = crt([((delta*dv) % e2, e2), ((-delta*dv) % e3, e3)])
    tot = 0j
    for m in range(1, U2):
        km = k(m)
        if km == 0 or gcd(m, o) > 1: continue
        for n in range(-(-U1//m), -(-U2//m)):
            if gcd(n, o) > 1: continue
            Q = d1*v*r*m*n; ph = a1*pow(n*m, -1, r)/r
            for j in range(1, J+1):
                g = Q/(math.pi**2*H*j*j)*math.sin(math.pi*H*j/Q)**2
                tot += km/n*g*2*math.cos(2*math.pi*j*ph)
    tb = 2*Qmax/(math.pi**2*H*J)*sb
    print("   (delta,d1,v,e2,e3)=(%d,%d,%d,%d,%d) u in [%d,%d) H=%g J=%d: Xi_u direct %+.8f  expansion %+.8f  |diff| %.1e <= tail bound %.1e : %s"
          % (delta, d1, v, e2, e3, U1, U2, H, J, xi, tot.real, abs(xi-tot.real), tb, "OK" if abs(xi-tot.real) <= tb else "FAIL"))
print("(2) inner variable u")
run_u(1, 1, 3, 7, 11, 256, 512, 9.0e4, 1500)
run_u(3, 3, 5, 7, 11, 128, 256, 2.0e5, 1500)
run_u(15, 5, 1, 13, 17, 200, 400, 3.0e5, 1500)
