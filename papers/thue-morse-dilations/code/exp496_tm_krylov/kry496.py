"""Exp 496: exact minimal polynomial of the start vector e_0 under exp 370's carry matrix M_a (x -> x M_a),
for a = 2^k +- 1, by modular iteration + Berlekamp-Massey (pred496.txt).

One step of x -> x M_a for odd a (state c = carry of xa; bit 0: c -> c>>1, bit 1: c -> (a+c)>>1, both with
sign (-1)^c), written with even/odd slices: e = x[0::2], o = x[1::2]:
   y[j] += e[j] - o[j]               (bit 0, j < (a+1)/2; o[j] = 0 past its end)
   y[(a-1)/2 + j] += e[j]             (bit 1, c = 2j)
   y[(a+1)/2 + j] -= o[j]             (bit 1, c = 2j+1)
Usage: python3 kry496.py kmin kmax   -> lines 'KRY ...' and 'POLY ...'"""
import os, sys, time
import numpy as np
import sympy
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

PRIMES = (2305843009213693951, 2305843009213693921)      # 2^61 - 1 and the prime below it (|step sums| < 3p < 2^63)


def step(x, a, p):
    y = np.zeros(a, dtype=np.int64)
    e, o = x[0::2], x[1::2]
    h = (a + 1) // 2
    y[:len(o)] += e[:len(o)] - o
    y[len(o):h] += e[len(o):]
    y[(a - 1) // 2:(a - 1) // 2 + len(e)] += e
    y[h:h + len(o)] -= o
    return y % p


def berlekamp_massey(s, p):
    C, B = [1], [1]; L, m, b = 0, 1, 1
    for n in range(len(s)):
        d = s[n]
        for i in range(1, L + 1): d = (d + C[i] * s[n - i]) % p
        if d == 0: m += 1; continue
        coef = d * pow(b, p - 2, p) % p
        T = C[:]
        C = C + [0] * (len(B) + m - len(C))
        for i, Bi in enumerate(B): C[i + m] = (C[i + m] - coef * Bi) % p
        if 2 * L <= n: L, B, b, m = n + 1 - L, T, d, 1
        else: m += 1
    return C[:L + 1]                 # s[n] + C1 s[n-1] + ... + CL s[n-L] = 0


def proj(x, r, p):
    """sum_c x[c] r[c] mod p, exact: x < 2^62 split into three 21-bit limbs, r < 2^20, chunks of 2^20 terms
    (each partial sum < 2^61)."""
    tot = 0
    for l in range(3):
        limb = (x >> (21 * l)) & ((1 << 21) - 1); acc = 0
        for i in range(0, len(x), 1 << 20):
            acc += int((limb[i:i + (1 << 20)] * r[i:i + (1 << 20)]).sum())
        tot += acc << (21 * l)
    return tot % p


def minpoly2(a, p, nterms, seed):
    rng = np.random.default_rng(seed)
    R = [rng.integers(0, 2 ** 20, a, dtype=np.int64) for _ in range(2)]
    x = np.zeros(a, dtype=np.int64); x[0] = 1
    S = [[], []]
    for _ in range(nterms):
        for j in range(2): S[j].append(proj(x, R[j], p))
        x = step(x, a, p)
    return [berlekamp_massey(s, p) for s in S]


def lift(C, p):
    return [c - p if c > p // 2 else c for c in C]


def main():
    k0, k1 = int(sys.argv[1]), int(sys.argv[2])
    print('#', provenance_line()); sys.stdout.flush()
    z = sympy.Symbol('z')
    for k in range(k0, k1 + 1):
        for s in (-1, 1):
            a = 2 ** k + s; t = time.time(); nterms = 4 * k + 40
            polys = []
            for i, p in enumerate(PRIMES):
                P = minpoly2(a, p, nterms, 496 + 7 * k + i)
                polys += [lift(C, p) for C in P]
            ok = all(q == polys[0] for q in polys)
            C = polys[0]; d = len(C) - 1
            ok = ok and 2 * d + 10 <= nterms and max(abs(c) for c in C) < 2 ** 40
            poly = sympy.Poly(sum(c * z ** (d - i) for i, c in enumerate(C)), z)
            roots = np.roots(C) if d > 0 else np.array([])
            r = max(abs(roots)) if d > 0 else 0.0
            eff = np.log2(r)
            fac = sympy.factor_list(poly.as_expr())[1]
            print('KRY k=%d a=%d dim=%d consistent=%s rho*=%.12f eff*=%.10f k*eff*=%.8f gamma*=%.8f (%.1fs)' % (
                k, a, d, ok, r, eff, k * eff, eff - 1, time.time() - t))
            print('POLY a=%d coeffs=%s factors=%s' % (a, C, ' * '.join('(%s)^%d' % (f.as_expr(), m) for f, m in fac)))
            sys.stdout.flush()


if __name__ == '__main__':
    main()
