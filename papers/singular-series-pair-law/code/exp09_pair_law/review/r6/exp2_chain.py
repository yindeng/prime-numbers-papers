#!/usr/bin/env python3
"""R6 experiment 2 (task A, interfaces): one inner sum Xi of (mw:TB), traced literally.

  Xi = sum_{e2 in E', (e2,q)=1, Z1<=e2<Z2} b(e2) E(c;Q),   Q = d1*u*v*e2*e3, q = u*v*e3
compared with
  sum_{0<|j|<=J} sum_{(m,q)=1} k(m) sum_{Z1/m<=n<Z2/m,(n,q)=1} (1/n) g_j(d1 q m n) e(j delta/(d1 q m n)) e(j a2 inv(nm)/q)
(Lemma mn:lem:phase(i), Remark mn:rem:ext, Lemma mn:lem:k(ii), (mi:tail)).  The difference must be
<= (2 Qmax/(pi^2 H J)) * sum |b(e2)|.   Written from the statements in the .tex files only.
"""
import math, cmath, random
from fractions import Fraction
from sympy import factorint, mod_inverse, gcd

def E_exact(x, n, H):
    # E(x;n) = sum_k w(x+kn) - H/n, w(h) = (1-|h|/H)_+
    x = x % n
    s = 0.0
    k = -int(H // n) - 2
    while True:
        h = x + k * n
        if h >= H: break
        if abs(h) < H: s += 1 - abs(h) / H
        k += 1
    return s - H / n

def b_of(z, delta):
    # b(z) for z odd squarefree prime to delta, else 0  (= b^infty(z))
    if z % 2 == 0: return 0.0
    f = factorint(z)
    r = 1.0
    for p, e in f.items():
        if e > 1 or delta % p == 0: return 0.0
        r *= 1.0 / (p - 4)
    return r

def k_of(m, delta):
    # k(q) = b^inf(q) - 1/q, k(q^2) = -b^inf(q)/q, k(q^j)=0 (j>=3)
    f = factorint(m)
    r = 1.0
    for p, e in f.items():
        binf = 0.0 if (p == 2 or delta % p == 0) else 1.0 / (p - 4)
        if e == 1: r *= binf - 1.0 / p
        elif e == 2: r *= -binf / p
        else: return 0.0
    return r

def crt(res_mod):
    x, M = 0, 1
    for r, m in res_mod:
        t = ((r - x) * mod_inverse(M % m, m)) % m if m > 1 else 0
        x += M * t; M *= m
    return x % M

def run(delta, d1, u, v, e3, E2, H, J, seed=0):
    q = u * v * e3
    assert gcd(2 * delta, q) == 1 and delta % d1 == 0 and gcd(d1, q) == 1
    e1 = d1 * u * v
    Z1, Z2 = E2, 2 * E2
    # a2: = -delta/d1 mod uv, = -2 delta inv(d1) mod e3
    a2 = crt([((-delta // d1) % (u * v), u * v), ((-2 * delta * mod_inverse(d1 % e3, e3)) % e3 if e3 > 1 else 0, e3)])
    assert gcd(a2, q) == 1
    # direct
    Xi = 0.0; sb = 0.0; Qmax = 0
    for e2 in range(Z1, Z2):
        if gcd(e2, q) != 1: continue
        b = b_of(e2, delta)
        if b == 0.0: continue
        Q = e1 * e2 * e3
        c = crt([(0, e1), (delta % e2, e2), ((-delta) % e3, e3)])
        Xi += b * E_exact(c, Q, H); sb += abs(b); Qmax = max(Qmax, Q)
    # unfolded
    tot = 0.0 + 0.0j
    ks = {}
    for m in range(1, Z2):
        if gcd(m, q) != 1: continue
        km = k_of(m, delta)
        if km == 0.0: continue
        lo = -(-Z1 // m); hi = -(-Z2 // m)      # ceil(Z1/m) <= n < ceil(Z2/m)  <=>  Z1 <= nm < Z2
        for n in range(lo, hi):
            if gcd(n, q) != 1: continue
            Qn = d1 * q * m * n
            inv = mod_inverse((n * m) % q, q)
            s = 0.0 + 0.0j
            for j in range(1, J + 1):
                g = (H / Qn) * (math.sin(math.pi * H * j / Qn) / (math.pi * H * j / Qn)) ** 2
                ph = (j * delta / Qn + (j * a2 * inv % q) / q) % 1.0
                s += 2 * g * math.cos(2 * math.pi * ph)        # j and -j
            tot += km * s / n
    tail = 2 * Qmax / (math.pi ** 2 * H * J) * sb
    print("delta=%d d1=%d (u,v,e3)=(%d,%d,%d) q=%d E2=%d H=%g J=%d: Xi=%.8f unfolded=%.8f diff=%.2e  tail bound=%.2e  sum|b|=%.4f"
          % (delta, d1, u, v, e3, q, E2, H, J, Xi, tot.real, abs(Xi - tot.real), tail, sb))
    assert abs(Xi - tot.real) <= tail

run(1, 1, 7, 11, 13, 300, 7 * 11 * 13 * 400.0, 200)
run(15, 3, 7, 11, 13, 300, 3 * 7 * 11 * 13 * 500.0, 200)
run(15, 15, 7, 1, 11, 400, 15 * 7 * 11 * 300.0, 300)
run(2, 1, 3, 5, 7, 500, 3 * 5 * 7 * 900.0, 300)     # 3 | q (b_3 = -1), delta even
run(105, 5, 11, 13, 17, 200, 5 * 11 * 13 * 17 * 250.0, 150)
print("OK")
