"""Exp 370: Thue-Morse along dilations, C_a(N) = (1/N) sum_{0<=n<N} t(n) t(an), t(n) = (-1)^{s_2(n)} (pred370.txt).

Automaton: read n's bits from the least significant end, state = carry c of the multiplication by a (0 <= c < a):
bit b -> v = a*b + c, out = v & 1, c' = v >> 1, sign (-1)^{b + out}. After the last bit, the remaining bits of
a*n are those of the final carry c: sign (-1)^{s_2(c)}.
  C_a(2^L) = 2^{-L} e_0^T M_a^L w,   w[c] = (-1)^{s_2(c)}   (exact)
  digit DP with a comparison flag gives C_a(N) exactly for any N.
rho_a = spectral radius of M_a; effective rate from e_0^T M^L w at large L.
Usage: python3 tm370.py {check|theory|fresh}"""
import os, sys
import numpy as np
from fractions import Fraction
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line


def matrix(a):
    M = np.zeros((a, a))
    for c in range(a):
        for b in (0, 1):
            v = a * b + c; M[c, v >> 1] += (-1) ** (b + (v & 1))
    return M


def wvec(a):
    return np.array([(-1) ** bin(c).count('1') for c in range(a)], dtype=float)


def exact_dyadic(a, L):
    """Integer sum_{n<2^L} t(n)t(an) via exact integer matrix powers."""
    vec = {0: 1}
    for _ in range(L):
        nv = {}
        for c, w in vec.items():
            for b in (0, 1):
                v = a * b + c; s = (-1) ** (b + (v & 1))
                nv[v >> 1] = nv.get(v >> 1, 0) + s * w
        vec = nv
    return sum(w * (-1) ** bin(c).count('1') for c, w in vec.items())


def exact_any(a, N):
    """Integer sum_{0<=n<N} t(n)t(an) by LSB-first digit DP with a comparison flag (0 equal, 1 less, 2 greater)."""
    bits = [(N >> i) & 1 for i in range(N.bit_length())]
    vec = {(0, 0): 1}
    for nb in bits:
        nv = {}
        for (c, f), w in vec.items():
            for b in (0, 1):
                v = a * b + c; s = (-1) ** (b + (v & 1))
                f2 = 1 if b < nb else (2 if b > nb else f)
                key = (v >> 1, f2); nv[key] = nv.get(key, 0) + s * w
        vec = nv
    return sum(w * (-1) ** bin(c).count('1') for (c, f), w in vec.items() if f == 1)


def popparity(x):
    x = x.astype(np.uint64)
    for s in (32, 16, 8, 4, 2, 1): x ^= x >> np.uint64(s)
    return (x & np.uint64(1)).astype(np.int8)


def direct(a, N, chunk=1 << 24):
    tot = 0
    for s in range(0, N, chunk):
        n = np.arange(s, min(s + chunk, N), dtype=np.uint64)
        tot += int(np.sum(1 - 2 * (popparity(n) ^ popparity(n * np.uint64(a))).astype(np.int64)))
    return tot


def rates(a, L=400):
    M = matrix(a); rho = max(abs(np.linalg.eigvals(M))) if a > 1 else 2.0
    v = np.zeros(a); v[0] = 1.0; logs = []
    w = wvec(a); lg = 0.0
    for i in range(L):
        v = v @ M; nrm = np.abs(v).max(); v /= nrm; lg += np.log2(nrm)
        if i == L // 2: half = lg
    eff = (lg - half) / (L - L // 2 - 1)               # effective log2 growth of the start-reachable part
    return rho, eff


def main():
    mode = sys.argv[1]
    print('#', provenance_line()); print('# mode=%s' % mode); sys.stdout.flush()
    if mode == 'check':                                # T1
        bad = 0
        for a in range(3, 102, 2):
            for L in (10, 16, 20, 24):
                d, e = direct(a, 1 << L), exact_dyadic(a, L)
                bad += d != e
            print('CHECK a=%d L=10,16,20,24 last direct=%d exact=%d' % (a, d, e)); sys.stdout.flush()
        print('CHECK mismatches=%d' % bad)
    elif mode == 'theory':                             # T2, T4
        for a in range(3, 1002, 2):
            rho, eff = rates(a)
            C24 = exact_dyadic(a, 24) / 2 ** 24
            print('RATE a=%d bin=%s ones=%d rho=%.6f log2rho=%.5f eff=%.5f exponent=%.5f C(2^24)=%+.6e' % (
                a, bin(a)[2:], bin(a).count('1'), rho, np.log2(rho), eff, eff - 1, C24))
            sys.stdout.flush()
    elif mode == 'fresh':                              # T3
        N = 10 ** 9
        for a in (3, 11, 25):
            d = direct(a, N); e = exact_any(a, N)
            print('FRESH a=%d N=%d direct=%d exact_dp=%d C=%+.6e z=%.1f' % (a, N, d, e, d / N, d / N * np.sqrt(N))); sys.stdout.flush()


if __name__ == '__main__':
    main()
