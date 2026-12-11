"""End-to-end check of the chain used in Lemma mw:lem:Xi:
   Xi = sum_{e2} b(e2) E(c;Q)   versus   sum_{0<|j|<=J} sum_m k(m) Theta_{j,m}   (Poisson + phase + free variable)."""
import math, cmath, numpy as np
from sympy import factorint
def e(x): return cmath.exp(2j*math.pi*x)
def crt(rm):
    x, M = 0, 1
    for r, m in rm:
        if m == 1: continue
        x += M*(((r-x)*pow(M, -1, m)) % m); M *= m
    return x % M
def run(delta, d1, u, v, e3, Z1, Z2, H, J):
    q = u*v*e3
    def binf(n):
        if n % 2 == 0 or math.gcd(n, delta) > 1: return 0.0
        f = factorint(n)
        if any(a > 1 for a in f.values()): return 0.0
        return float(np.prod([1/(p-4) for p in f])) if f else 1.0
    def k(m):
        out = 1.0
        for p, a in factorint(m).items():
            bp = binf(p)
            if a == 1: out *= bp - 1/p
            elif a == 2: out *= -bp/p
            else: return 0.0
        return out
    def N(c, Q):
        c %= Q; tot = 0.0; h = c
        while h < H: tot += 1 - h/H; h += Q
        h = c - Q
        while h > -H: tot += 1 + h/H; h -= Q
        return tot
    # direct
    xi = 0.0
    for e2 in range(Z1, Z2):
        b = binf(e2)
        if b == 0 or math.gcd(e2, q) > 1: continue
        Q = d1*q*e2; c = crt([(0, d1*u*v), (delta % e2, e2), (-delta % e3, e3)])
        xi += b*(N(c, Q) - H/Q)
    # expansion
    a2 = crt([((-(delta//d1)) % (u*v), u*v), ((-2*delta*pow(d1, -1, e3)) % e3, e3)])
    js = np.concatenate([np.arange(-J, 0), np.arange(1, J+1)]).astype(float)
    tot = 0.0
    for m in range(1, Z2):
        km = k(m)
        if km == 0 or math.gcd(m, q) > 1: continue
        for n in range(-(-Z1//m), -(-Z2//m)):          # Z1/m <= n < Z2/m
            if math.gcd(n, q) > 1: continue
            Q = d1*q*m*n
            g = (Q/(math.pi**2*H*js**2))*np.sin(math.pi*H*js/Q)**2
            ph = np.exp(2j*math.pi*js*(delta/Q + a2*pow(n*m, -1, q)/q))
            tot += km/n*float(np.sum(g*ph).real)
    return xi, tot
for args in [(1,1,7,11,13,150,420,2.0e5,4000),(3,3,5,7,11,100,300,6.0e4,4000),(2,1,3,5,7,400,900,3.3e4,4000),(15,5,7,1,11,300,700,5.0e4,4000)]:
    a, b = run(*args); print(args, " direct Xi = %+.6f   expansion = %+.6f   diff %.1e" % (a, b, a-b))
