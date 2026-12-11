"""Exp 715: Hecke relation of exp 714 with lambda_Q = (12/Q) a_Q(E_l) for curves E_l of conductor 6l.
usage: hecke715.py BINDIR l,... QMIN QMAX   prints per (l, Q): best lambda, its fit, curve lambda, curve failures (e = -1)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
CURVES = {11: (1, 0, 0, -45, 81), 17: (1, 0, 0, -114, -396), 19: (1, 0, 0, -8, 0), 29: (1, 0, 0, -1, 137), 31: (1, 0, 0, 15, 9),
          37: (1, 0, 0, 2, -4), 41: (1, 0, 0, -29, -51), 43: (1, 0, 0, -2, 0), 61: (1, 0, 0, -5, 33), 71: (1, 0, 0, -20, 48),
          73: (1, 0, 0, -13, -19)}
def legv(a, q):
    a = np.asarray(a) % q; t = np.zeros(q, int); t[[(k * k) % q for k in range(1, q)]] = 1
    r = np.where(t[a] == 1, 1, -1); r[a == 0] = 0; return r
def ap(c, p):
    """a_p = -sum_x ((4x^3 + b2 x^2 + 2 b4 x + b6)/p) for odd p (also the right value at multiplicative p)."""
    a1, a2, a3, a4, a6 = c; x = np.arange(p, dtype=np.int64)
    f = (4 * x ** 3 % p + (a1 * a1 + 4 * a2) * x * x + 2 * (2 * a4 + a1 * a3) * x + (a3 * a3 + 4 * a6)) % p
    return int(-legv(f, p).sum())
def chi12(q): return 1 if q % 12 in (1, 11) else -1
def primes(a, b): return [q for q in range(max(a, 5), b + 1) if all(q % r for r in range(2, int(q ** .5) + 1))]
if __name__ == '__main__':
    bdir = sys.argv[1]; L = [int(x) for x in sys.argv[2].split(',')]; qa, qb = int(sys.argv[3]), int(sys.argv[4])
    print(provenance_line()); print(f"# hecke715: e = -1; Q prime in [{qa}, {qb}]; curve lambda = (12/Q) a_Q(E_l) mod l")
    for l in L:
        s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64); p = np.fromfile(f'{bdir}/p{l}.bin', np.uint8).astype(np.int64)
        n = np.arange(len(s)); a = (12 * s + ((24 * n - 1) % l) * p) % l; top = len(s) - 1
        inv = np.array([0] + [pow(k, -1, l) for k in range(1, l)])
        for q in primes(qa, qb):
            if q == l: continue
            Nmax = 24 * top - 1
            N = np.arange(23, Nmax // (q * q) + 1, 24); N = N[(q * q * N) % 24 == 23]
            m = (N + 1) // 24; m2 = (q * q * N + 1) // 24; e = legv(1 - 24 * m2, l)
            k = (e == -1) & (m2 <= top); N, m, m2 = N[k], m[k], m2[k]
            if len(N) == 0: continue
            third = np.zeros(len(m), np.int64); h = N % (q * q) == 0; third[h] = a[((N[h] // (q * q)) + 1) // 24]
            lhs = (a[m2] + chi12(q) * legv(-N, q) * a[m] + q * third) % l
            nz = a[m] != 0; imp = (lhs[nz] * inv[a[m[nz]]]) % l
            if len(imp): vals, cnt = np.unique(imp, return_counts=True); best = int(vals[cnt.argmax()])
            else: best = -1
            fit = int(((lhs - best * a[m]) % l == 0).sum())
            cl = None if l not in CURVES else (chi12(q) * ap(CURVES[l], q)) % l
            cf = '' if cl is None else f" curve {cl} failures {int(((lhs - cl * a[m]) % l != 0).sum())}"
            print(f"l={l} Q={q} N {len(N)} best {best} fits {fit} ({fit / len(N):.4f}){cf}", flush=True)
