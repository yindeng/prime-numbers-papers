"""Independent implementation of the objects of setup.tex, exact rational arithmetic.
Everything is derived from the singular-series definition (nu_p counts), NOT from the formulas (rs:local)."""
from fractions import Fraction as Fr
from itertools import product
from math import gcd, floor, ceil

def odd_primes_upto(y):
    return [p for p in range(3, int(y)+1) if all(p % q for q in range(2, int(p**0.5)+1))]

def nu(p, pts):
    return len({x % p for x in pts})

def g_from_def(p, h, delta):
    """(1 - nu_p({0,delta,h,h+delta})/p) / (1 - nu_p({0,delta})/p)^2 -- definition via residue counts."""
    return (1 - Fr(nu(p, [0, delta, h, h+delta]), p)) / (1 - Fr(nu(p, [0, delta]), p))**2

def local_paper(p, delta):
    """G_p, a_p, b_p as in (rs:local)."""
    if delta % p:
        return Fr(p*(p-4), (p-2)**2), Fr(2, p-4), Fr(1, p-4)
    return Fr(p*(p-2), (p-1)**2), Fr(1, p-2), Fr(0)

def w(h, H):
    v = 1 - Fr(abs(h)) / H
    return v if v > 0 else Fr(0)

def N(x, n, H):
    """sum_k w(x+kn) for integer x, n>=1, exact."""
    kmin = ceil((-H - x) / n) - 1
    kmax = floor((H - x) / n) + 1
    return sum(w(x + k*n, H) for k in range(kmin, kmax+1))

def E(x, n, H):
    return N(x, n, H) - H / n

def crt(res_mods):
    x, m = 0, 1
    for r, n in res_mods:
        # solve x + m*t = r mod n
        t = ((r - x) * pow(m, -1, n)) % n if n > 1 else 0
        x, m = x + m*t, m*n
    return x % m, m

def divisors_sqfree(primes):
    out = [1]
    for p in primes:
        out += [d*p for d in out]
    return out

def factor_in(n, primes):
    return [p for p in primes if n % p == 0]

def phi_sqfree(n, primes):
    r = 1
    for p in factor_in(n, primes):
        r *= p-1
    return r

def mu_sqfree(n, primes):
    return -1 if len(factor_in(n, primes)) % 2 else 1

def triples(primes, delta):
    """all t in T: each prime -> none / e1 / e2 / e3 (e2,e3 only if p does not divide delta)."""
    opts = [(0, 1) if delta % p == 0 else (0, 1, 2, 3) for p in primes]
    for ch in product(*opts):
        e = [1, 1, 1, 1]
        for p, c in zip(primes, ch):
            e[c] *= p
        yield e[1], e[2], e[3]
