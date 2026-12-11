"""Numerical checks of Lemma mn:lem:phase, Lemma m3:lem:mean and Lemma mn:lem:k(ii)."""
import math, random, cmath
from sympy import mobius, totient, factorint, primerange
random.seed(3)
def e(x): return cmath.exp(2j*math.pi*x)
def crt(res_mods):
    x, M = 0, 1
    for r, m in res_mods:
        if m == 1: continue
        t = ((r - x) * pow(M, -1, m)) % m; x += M * t; M *= m
    return x % M
def ram(q, j): return sum(int(mobius(q//g))*g for g in range(1, q+1) if q % g == 0 and j % g == 0)
def sqf_coprime(n, delta): return n % 2 == 1 and all(v == 1 for v in factorint(n).values()) and math.gcd(n, delta) == 1
worst = 0; cnt = 0
for trial in range(4000):
    delta = random.choice([1, 2, 3, 5, 6, 15, 21])
    d1 = random.choice([g for g in range(1, delta+1) if delta % g == 0 and g % 2 == 1 and all(v == 1 for v in factorint(g).values())])
    xs = [random.choice([1, 1, 3, 5, 7, 11, 13, 17, 19, 23, 33, 35, 55, 77, 91, 143]) for _ in range(4)]
    u, v, e2, e3 = xs
    if not all(sqf_coprime(z, delta) for z in xs): continue
    if any(math.gcd(xs[i], xs[k]) > 1 for i in range(4) for k in range(i+1, 4)): continue
    e1 = d1*u*v; Q = e1*e2*e3; c = crt([(0, e1), (delta % e2, e2), (-delta % e3, e3)]); j = random.randint(-9, 9) or 1
    lhs = e(j*c/Q)
    # (i)
    q = u*v*e3
    if q > 1:
        a2 = crt([((-(delta//d1)) % (u*v) if u*v > 1 else 0, u*v), ((-2*delta*pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
        assert math.gcd(a2, q) == 1
        rhs = e(j*delta/Q) * e(j*a2*pow(e2, -1, q)/q)
    else: rhs = e(j*delta/Q)
    worst = max(worst, abs(lhs - rhs))
    # (iii)
    r = e2*e3
    if r > 1:
        a1 = crt([((delta*pow(d1*v, -1, e2)) % e2 if e2 > 1 else 0, e2), ((-delta*pow(d1*v, -1, e3)) % e3 if e3 > 1 else 0, e3)])
        worst = max(worst, abs(lhs - e(j*a1*pow(u, -1, r)/r)))
    # means (Lemma m3:lem:mean): bullet = +  (classes c' = delta mod d1 e2, c' - delta unit mod q), bullet = 0
    if 1 < q <= 300:
        n_p = d1*e2; cls = [cc for cc in range(Q) if (cc - delta) % n_p == 0 and math.gcd(cc - delta, q) == 1]
        assert len(cls) == int(totient(q)) and c in cls
        mean = sum(e(j*cc/Q) for cc in cls)/len(cls)
        worst = max(worst, abs(mean - e(j*delta/Q)*ram(q, j)/int(totient(q))))
    if 1 < r <= 300:
        cls = [cc for cc in range(Q) if cc % e1 == 0 and math.gcd(cc, r) == 1]
        assert len(cls) == int(totient(r)) and c in cls
        mean = sum(e(j*cc/Q) for cc in cls)/len(cls)
        worst = max(worst, abs(mean - ram(r, j)/int(totient(r))))
    cnt += 1
print("phase/mean checks:", cnt, "worst deviation %.2e" % worst)
# Lemma k(ii): b^infty = (1/n) * k
for delta in (1, 3, 15):
    def binf(n):
        if n % 2 == 0 or math.gcd(n, delta) > 1: return 0.0
        f = factorint(n)
        if any(vv > 1 for vv in f.values()): return 0.0
        out = 1.0
        for p in f: out *= 1/(p-4)
        return out
    def k(m):
        out = 1.0
        for p, a in factorint(m).items():
            bp = binf(p)
            if a == 1: out *= bp - 1/p
            elif a == 2: out *= -bp/p
            else: return 0.0
        return out
    w = max(abs(binf(n) - sum(k(m)/(n//m) for m in range(1, n+1) if n % m == 0)) for n in range(1, 3000))
    tot = sum(abs(k(m))*m**(1/3) for m in range(1, 200000))
    print("delta=%d  max |b - (1/n)*k| for n<3000: %.1e;  partial sum of |k(m)| m^(1/3), m<2e5: %.3f" % (delta, w, tot))
