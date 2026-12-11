"""Exp 502: Krylov dimension d(a) of e_0 under exp 370's carry matrix M_a (x -> x M_a) by modular Berlekamp-Massey,
and the missing factor when d(a) < dimS(a) = (a+3)/2 (pred502.txt).
Usage: python3 def502.py amin amax > def502_out.txt"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

PR = (2147483647, 2147483629)


def stepper(a, p):
    c = np.arange(a); s = np.where(c & 1, -1, 1); n0, n1 = c >> 1, (a + c) >> 1
    def step(x):
        w = (s * x) % p
        y = np.zeros(a, dtype=np.int64); np.add.at(y, n0, w); np.add.at(y, n1, w)
        return y % p
    return step


def bm(seq, p):
    C, B = [1], [1]; L, m, b = 0, 1, 1
    for n in range(len(seq)):
        d = seq[n]
        for i in range(1, L + 1): d = (d + C[i] * seq[n - i]) % p
        if d == 0: m += 1; continue
        coef = d * pow(b, p - 2, p) % p; T = C[:]
        C = C + [0] * (len(B) + m - len(C))
        for i, Bi in enumerate(B): C[i + m] = (C[i + m] - coef * Bi) % p
        if 2 * L <= n: L, B, b, m = n + 1 - L, T, d, 1
        else: m += 1
    return C[:L + 1]          # monic-reversed: z^L + C1 z^{L-1} + ... + CL


def sequences(a, p, x0, R, nterms):
    step = stepper(a, p); x = x0.copy(); S = [[] for _ in R]
    for _ in range(nterms):
        for j, r in enumerate(R): S[j].append(int(((x * r) % p).sum() % p))
        x = step(x)
    return S


def polydiv(num, den, p):
    """num, den as coefficient lists, highest degree first, den monic. Returns (quotient, remainder)."""
    num = num[:]; q = []
    for i in range(len(num) - len(den) + 1):
        c = num[i] % p; q.append(c)
        if c:
            for j in range(len(den)): num[i + j] = (num[i + j] - c * den[j]) % p
    return q, [v % p for v in num[len(q):]]


def eig1_multiplicity(a):
    """Geometric multiplicity of eigenvalue 1 of M restricted to S (float rank, integer basis
    e_0, e_{a-1}, e_mid, e_c + e_{a-1-c})."""
    B = np.zeros(((a + 3) // 2, a)); B[0, 0] = 1; B[1, a - 1] = 1; B[2, (a - 1) // 2] = 1
    for i, c in enumerate(range(1, (a - 1) // 2)): B[3 + i, c] = B[3 + i, a - 1 - c] = 1
    c = np.arange(a); s = np.where(c & 1, -1.0, 1.0)
    Y = np.zeros_like(B)
    for i in range(len(B)):
        w = s * B[i]; Y[i] = np.bincount(c >> 1, weights=w, minlength=a) + np.bincount((a + c) >> 1, weights=w, minlength=a)
    H = np.linalg.lstsq(B.T, Y.T, rcond=None)[0].T
    return len(H) - np.linalg.matrix_rank(H - np.eye(len(H)), tol=1e-7)


def main():
    a0, a1 = int(sys.argv[1]), int(sys.argv[2])
    print('#', provenance_line()); sys.stdout.flush()
    rng = np.random.default_rng(502)
    for a in range(a0 | 1, a1 + 1, 2):
        t = time.time(); dS = (a + 3) // 2; nterms = 2 * dS + 20
        e0 = np.zeros(a, dtype=np.int64); e0[0] = 1
        polys = []
        for p in PR:
            R = [rng.integers(0, p, a, dtype=np.int64) for _ in range(2)]
            polys += [bm(s, p) for s in sequences(a, p, e0, R, nterms)]
        degs = [len(P) - 1 for P in polys]
        d = max(degs); ok = len(set(degs)) == 1      # BM degree can only fall short of d (unlucky projection)
        extra = ''
        if d < dS:
            p = PR[0]
            # minimal polynomial of M on S, from a random symmetric start vector (generic: degree dimS)
            xr = rng.integers(0, p, a, dtype=np.int64); xr[1:a - 1] = np.maximum(xr[1:a - 1], xr[1:a - 1][::-1])
            R = [rng.integers(0, p, a, dtype=np.int64)]
            Pfull = bm(sequences(a, p, xr, R, 2 * dS + 20)[0], p)
            q, r = polydiv(Pfull, max(polys[:2], key=len), p)
            qs = [v - p if v > p // 2 else v for v in q]
            extra = ' degS_minpoly=%d divides=%s missing_factor=%s eig1_mult=%d' % (len(Pfull) - 1, all(v == 0 for v in r), qs if len(qs) <= 6 else '[deg %d]' % (len(qs) - 1), eig1_multiplicity(a))
        print('DEF a=%d bin=%s mod3=%d d=%d dimS=%d D=%d consistent=%s%s (%.1fs)' % (
            a, bin(a)[2:], a % 3, d, dS, dS - d, ok, extra, time.time() - t))
        sys.stdout.flush()


if __name__ == '__main__':
    main()
