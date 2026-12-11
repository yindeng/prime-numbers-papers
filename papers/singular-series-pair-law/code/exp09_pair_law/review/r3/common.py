# Common definitions for the R3 referee checks (independent of ../../tests).
from fractions import Fraction as Fr
from math import gcd, floor, pi, sin, cos, log, sqrt
import cmath
import itertools


def primes_upto(n):
    s = [True] * (n + 1)
    s[0:2] = [False, False]
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            for k in range(i * i, n + 1, i):
                s[k] = False
    return [i for i in range(n + 1) if s[i]]


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def is_sqfree_odd(n):
    if n % 2 == 0:
        return False
    return all(e == 1 for e in factor(n).values())


def phi(n):
    r = n
    for p in factor(n):
        r = r // p * (p - 1)
    return r


def mu(n):
    f = factor(n)
    if any(e > 1 for e in f.values()):
        return 0
    return (-1) ** len(f)


def omega(n):
    return len(factor(n))


def divisors(n):
    ds = [1]
    for p, e in factor(n).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)


# ---- local weights (setup.tex, eq. rs:local) -------------------------------------------
def G_p(p, delta):
    if delta % p:
        return Fr(p * (p - 4), (p - 2) ** 2)
    return Fr(p * (p - 2), (p - 1) ** 2)


def a_p(p, delta):
    return Fr(2, p - 4) if delta % p else Fr(1, p - 2)


def b_p(p, delta):
    return Fr(1, p - 4) if delta % p else Fr(0)


def g_p(p, h, delta):
    return G_p(p, delta) * (1 + a_p(p, delta) * (h % p == 0)
                            + b_p(p, delta) * (((h - delta) % p == 0) + ((h + delta) % p == 0)))


def gbar_p(p, x, delta):
    return (p - g_p(p, x, delta)) / (p - 1)


def a_of(e, delta):
    r = Fr(1)
    for p in factor(e):
        r *= a_p(p, delta)
    return r


def b_of(e, delta):
    r = Fr(1)
    for p in factor(e):
        r *= b_p(p, delta)
    return r


def crt(res_mod):
    """res_mod: list of (residue, modulus) pairwise coprime -> residue mod product."""
    x, M = 0, 1
    for r, m in res_mod:
        # solve x + M*t = r mod m
        t = ((r - x) * pow(M, -1, m)) % m if m > 1 else 0
        x += M * t
        M *= m
    return x % M, M


def w(h, H):
    return max(0.0, 1 - abs(h) / H)


def N_cnt(x, n, H):
    # sum_k w(x + k n)
    x = x % n
    tot = 0.0
    k = -int(H // n) - 2
    while x + k * n < H:
        tot += w(x + k * n, H)
        k += 1
    return tot


def E_fn(x, n, H):
    return N_cnt(x, n, H) - H / n


def gj(j, Q, H):
    th = pi * H * j / Q
    return (H / Q) * (sin(th) / th) ** 2


def e(x):
    return cmath.exp(2j * pi * x)


def ramanujan(q, a):
    # c_q(a) for squarefree q
    r = 1
    for p in factor(q):
        r *= (p - 1) if a % p == 0 else -1
    return r
