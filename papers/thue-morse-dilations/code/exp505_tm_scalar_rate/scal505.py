"""Exp 505: the scalar correlation sums S_a(L) = sum_{n<2^L} t(n)t(an) for a = 2^k +- 1, exactly (pred505.txt).
Usage: python3 scal505.py > scal505_out.txt"""
import os, sys
from fractions import Fraction
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line


def sums(a, nL):
    """S(0..nL-1) exactly: exp 370's automaton with Python integers (object arrays)."""
    c = np.arange(a); s = np.where(c & 1, -1, 1); n0, n1 = c >> 1, (a + c) >> 1
    w = np.array([(-1) ** bin(int(v)).count('1') for v in c], dtype=object)
    x = np.zeros(a, dtype=object); x[0] = 1; out = []
    for _ in range(nL):
        out.append(int((x * w).sum()))
        v = s * x; y = np.zeros(a, dtype=object)
        np.add.at(y, n0, v); np.add.at(y, n1, v); x = y
    return out


def bm_q(seq):
    """Berlekamp-Massey over Q; returns monic minimal polynomial coefficients, highest degree first."""
    seq = [Fraction(v) for v in seq]
    C, B = [Fraction(1)], [Fraction(1)]; L, m, b = 0, 1, Fraction(1)
    for n in range(len(seq)):
        d = seq[n] + sum(C[i] * seq[n - i] for i in range(1, L + 1))
        if d == 0: m += 1; continue
        T = C[:]; coef = d / b
        C = C + [Fraction(0)] * (len(B) + m - len(C))
        for i, Bi in enumerate(B): C[i + m] -= coef * Bi
        if 2 * L <= n: L, B, b, m = n + 1 - L, T, d, 1
        else: m += 1
    return C[:L + 1]


def main():
    print('#', provenance_line()); sys.stdout.flush()
    z = sp.Symbol('z')
    for k in range(2, 21):
        Sp = sums(2 ** k + 1, k + 1); Sm = sums(2 ** k - 1, 2)
        print('S1S2 k=%d S_{2^k+1}(1..k)=all zero: %s  S_{2^k-1}(1)=%d expected %d' % (
            k, all(v == 0 for v in Sp[1:k + 1]), Sm[1], 1 + (-1) ** (k - 1)))
        sys.stdout.flush()
    for k in range(2, 17):
        for sgn in (1, -1):
            a = 2 ** k + sgn; S = sums(a, 4 * k + 20)
            C = bm_q(S); nu = sp.Poly([sp.Rational(v.numerator, v.denominator) for v in C], z)
            F = z ** (k + 1) - z + 2 if sgn == 1 else sp.cancel((z ** (k + 1) + (-1) ** k * (z + 2)) / (z + 1))
            mu = sp.Poly(sp.expand((z - 1) * F), z)
            q, r = sp.div(mu, nu)
            print('S3 k=%d a=%d deg nu=%d deg mu=%d nu divides mu: %s quotient=%s F divides nu: %s' % (
                k, a, nu.degree(), mu.degree(), r.is_zero, q.as_expr(), sp.div(nu, sp.Poly(F, z))[1].is_zero))
            sys.stdout.flush()
    for k in range(3, 9):
        for sgn in (1, -1):
            a = 2 ** k + sgn; L = 40 * k; S = sums(a, L + 1)
            F = [1] + [0] * (k - 1) + [-1, 2] if sgn == 1 else np.polydiv(np.array([1] + [0] * (k - 1) + [(-1) ** k, 2 * (-1) ** k], float), [1, 1])[0]
            r = max(abs(np.roots(F)))
            est = max(abs(S[j]) ** (1.0 / j) for j in range(L - 5 * k, L + 1) if S[j] != 0)
            print('S4 k=%d a=%d r_k=%.6f max_{L in [35k,40k]} |S(L)|^(1/L)=%.6f rel diff=%.4f' % (k, a, r, est, est / r - 1))
            sys.stdout.flush()


if __name__ == '__main__':
    main()
