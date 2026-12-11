"""Independent helpers for refereeing lemmaK.tex (written from the definitions in the .tex only)."""
import cmath, math, itertools, random
from math import gcd, log, sqrt, floor, pi

def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b"\0\0"
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]

def factor(n):
    f = []; d = 2
    while d * d <= n:
        if n % d == 0:
            f.append(d)
            while n % d == 0: n //= d
        d += 1
    if n > 1: f.append(n)
    return f

def omega(n): return len(factor(n))

def e(x):  # e(x) = exp(2 pi i x)
    return cmath.exp(2j * pi * x)

def ramanujan(q, a):
    return sum(e(a * n / q) for n in range(q) if gcd(n, q) == 1).real

def ramanujan_sf(q, a):
    r = 1
    for p in factor(q):
        r *= (p - 1) if a % p == 0 else -1
    return r

def ints_in(lo, hi, lo_closed, hi_closed):
    """integers in the real interval with endpoints lo<=hi"""
    A = math.ceil(lo) if lo_closed else math.floor(lo) + 1
    B = math.floor(hi) if hi_closed else math.ceil(hi) - 1
    return A, B  # empty if A > B

def U(a, Q, T, A, B):
    """U(a;Q;T;J), J = {A..B}; T = list of (t, eps)."""
    if Q == 1:
        return complex(max(0, B - A + 1))
    s = 0j
    for m in range(A, B + 1):
        R = 0; ok = True
        for (t, ep) in T:
            x = (m + t) % Q
            if gcd(x, Q) != 1: ok = False; break
            R += ep * pow(x, -1, Q)
        if ok:
            s += e(((a * R) % Q) / Q)
    return s

def S(a, q, A, B):
    return U(a, q, [(0, 1)], A, B)
