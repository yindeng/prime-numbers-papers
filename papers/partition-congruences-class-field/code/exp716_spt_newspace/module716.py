"""Exp 716: the Hecke module generated mod l by the e = -1 part of a(n) = 12 spt(n) + (24n - 1) p(n), N = 24n - 1.
T_Q acts as in exp 714: (T_Q v)(N) = v(Q^2 N) + (12/Q)(-N/Q) v(N) + Q v(N/Q^2) (last term when Q^2 | N).
usage: module716.py BINDIR l,...
For each l: rank r of {a, T_Q a : Q in 5..23, Q != l} over the common n-range, a greedy basis B (cheapest words first),
and for Q in 5, 7, 11, 13 the matrix M_Q with T_Q B = B M_Q (solved on pivot rows, checked on every row), with its
characteristic polynomial mod l (leading coefficient first) and the number of rows where the check fails."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
WORDS = [(), (5,), (7,), (11,), (13,), (17,), (19,), (23,)]
QS = (5, 7, 11, 13)
def legv(a, q):
    a = np.asarray(a) % q; t = np.zeros(q, int); t[[(k * k) % q for k in range(1, q)]] = 1
    r = np.where(t[a] == 1, 1, -1); r[a == 0] = 0; return r
def chi12(q): return 1 if q % 12 in (1, 11) else -1
def T(v, q, l):
    top = len(v) - 1; nmax = ((24 * top - 1) // (q * q) + 1) // 24
    n = np.arange(nmax + 1); N = 24 * n - 1; N[0] = 1
    out = np.zeros(nmax + 1, np.int64); n2 = (q * q * N + 1) // 24; ok = (q * q * N) % 24 == 23
    out[ok] = v[n2[ok]]
    out = (out + chi12(q) * legv(-N, q) * v[:nmax + 1]) % l
    h = N % (q * q) == 0; out[h] = (out[h] + q * v[((N[h] // (q * q)) + 1) // 24]) % l
    out[0] = 0; return out
def apply(v, w, l):
    for q in w: v = T(v, q, l)
    return v
def rref_rows(A, l):
    """A: k x R int matrix mod l. Returns (independent row indices in order, pivot columns)."""
    A = A.copy() % l; k = A.shape[0]; basis = []; red = []; piv = []
    for i in range(k):
        v = A[i].copy()
        for (b, c) in zip(red, piv):
            if v[c]: v = (v - v[c] * b) % l
        nz = np.nonzero(v)[0]
        if len(nz):
            c = nz[0]; v = (v * pow(int(v[c]), -1, l)) % l
            for j in range(len(red)):
                if red[j][c]: red[j] = (red[j] - red[j][c] * v) % l
            red.append(v); piv.append(c); basis.append(i)
    return basis, piv
def solve_mod(A, B, l):
    """A: r x r invertible, B: r x m; returns A^{-1} B mod l."""
    r = A.shape[0]; M = np.concatenate([A % l, B % l], axis=1).astype(object)
    for c in range(r):
        p = next(i for i in range(c, r) if M[i, c] % l)
        M[[c, p]] = M[[p, c]]; M[c] = (M[c] * pow(int(M[c, c]), -1, l)) % l
        for i in range(r):
            if i != c and M[i, c] % l: M[i] = (M[i] - M[i, c] * M[c]) % l
    return np.array(M[:, r:] % l, dtype=np.int64)
def charpoly(M, l):
    """Faddeev-LeVerrier is unsafe mod small l; use Hessenberg-free determinant expansion via sympy-free interpolation."""
    r = M.shape[0]
    def det(A):
        A = [[int(x) % l for x in row] for row in A]; n = len(A); d = 1
        for c in range(n):
            p = next((i for i in range(c, n) if A[i][c]), None)
            if p is None: return 0
            if p != c: A[c], A[p] = A[p], A[c]; d = -d
            d = d * A[c][c] % l; iv = pow(A[c][c], -1, l)
            for i in range(c + 1, n):
                f = A[i][c] * iv % l
                if f: A[i] = [(x - f * y) % l for x, y in zip(A[i], A[c])]
        return d % l
    xs = list(range(r + 1)); ys = [det([[(x if i == j else 0) - int(M[i, j]) for j in range(r)] for i in range(r)]) for x in xs]
    # Lagrange interpolation mod l (r + 1 <= l points)
    coef = [0] * (r + 1)
    for i, xi in enumerate(xs):
        num = [1]; den = 1
        for j, xj in enumerate(xs):
            if j == i: continue
            num = [(a - xj * b) % l for a, b in zip(num + [0], [0] + num)]; den = den * (xi - xj) % l
        f = ys[i] * pow(den, -1, l) % l
        coef = [(c + f * a) % l for c, a in zip(coef, num)]
    return coef
if __name__ == '__main__':
    bdir = sys.argv[1]; L = [int(x) for x in sys.argv[2].split(',')]
    print(provenance_line()); print("# module716: e = -1 part; words", WORDS, "; Q", QS)
    for l in L:
        s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64); p = np.fromfile(f'{bdir}/p{l}.bin', np.uint8).astype(np.int64)
        n = np.arange(len(s)); a = (12 * s + ((24 * n - 1) % l) * p) % l; a = np.where(legv(1 - 24 * n, l) == -1, a, 0); a[0] = 0
        words = [w for w in WORDS if l not in w]
        vecs = [apply(a, w, l) for w in words]; m = min(len(v) for v in vecs)
        A = np.array([v[:m] for v in vecs]); idx, piv = rref_rows(A, l); B = [words[i] for i in idx]; r = len(B)
        print(f"l={l} rank {r} of {len(words)} vectors on n<={m - 1} basis {B}", flush=True)
        for q in QS:
            if q == l: continue
            TB = [apply(a, w + (q,), l) for w in B]; BB = [apply(a, w, l) for w in B]; mm = min(len(v) for v in TB)
            X = np.array([v[:mm] for v in BB]); Y = np.array([v[:mm] for v in TB])
            ri, pc = rref_rows(X.T.copy(), l)            # independent rows of the (rows x r) matrix
            if len(ri) < r: print(f"l={l} Q={q} too few rows ({mm})"); continue
            Mq = solve_mod(X.T[ri], Y.T[ri], l)          # X^T Mq = Y^T  (columns are basis vectors)
            fail = int((((X.T @ Mq) - Y.T) % l != 0).any(axis=1).sum())
            print(f"l={l} Q={q} rows {mm} failures {fail} charpoly {charpoly(Mq, l)}", flush=True)
