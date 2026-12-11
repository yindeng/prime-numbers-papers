"""Exp 498: dimension d(a) of the Krylov space of e_0 under exp 370's carry matrix M_a (x -> x M_a), and the
exact rate eff*(a) = log2 spectral radius of M_a restricted to that space, for odd a (pred498.txt).

d(a): rank modulo two primes p < 2^31 of the matrix whose rows are e_0 M^L, L = 0..a (Krylov space dimension
is at most a), by Gaussian elimination with int64 arithmetic. eff*: Arnoldi with exactly d steps from e_0
(modified Gram-Schmidt, re-orthogonalised twice); the Ritz values are the eigenvalues of the restriction,
and h_{d+1,d} (printed) must be ~0. Usage: python3 kry498.py amin amax > out"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

PR = (2147483647, 2147483629)


def maps(a):
    c = np.arange(a); return c >> 1, (a + c) >> 1, np.where(c & 1, -1, 1)


def step(x, a, n0, n1, s):
    w = s * x
    return np.bincount(n0, weights=w, minlength=a) + np.bincount(n1, weights=w, minlength=a)


def krylov_rank(a, p):
    n0, n1, s = maps(a)
    X = np.zeros((a + 1, a), dtype=np.int64); x = np.zeros(a, dtype=np.int64); x[0] = 1
    for L in range(a + 1):
        X[L] = x
        y = np.zeros(a, dtype=np.int64); w = (s * x) % p
        np.add.at(y, n0, w); np.add.at(y, n1, w); x = y % p
    r = 0; rows, cols = X.shape
    for c in range(cols):
        piv = np.nonzero(X[r:, c])[0]
        if len(piv) == 0: continue
        i = r + piv[0]
        if i != r: X[[r, i]] = X[[i, r]]
        inv = pow(int(X[r, c]), p - 2, p); X[r] = (X[r] * inv) % p
        f = X[r + 1:, c].copy(); nz = np.nonzero(f)[0]
        if len(nz):
            X[r + 1 + nz] = (X[r + 1 + nz] - (f[nz, None] * X[r]) % p) % p
        r += 1
        if r == rows: break
    return r


def arnoldi_rate(a, d):
    n0, n1, s = maps(a)
    V = np.zeros((d + 1, a)); H = np.zeros((d + 1, d)); V[0, 0] = 1.0
    for j in range(d):
        w = step(V[j], a, n0, n1, s)
        for _ in range(2):
            h = V[:j + 1] @ w; w = w - h @ V[:j + 1]; H[:j + 1, j] += h
        H[j + 1, j] = np.linalg.norm(w)
        if j + 1 < d: V[j + 1] = w / H[j + 1, j]
    ev = np.linalg.eigvals(H[:d, :d])
    return max(abs(ev)), H[d, d - 1], ev


def sym_basis(a):
    """Orthonormal basis (rows) of S = {x : x[c] = x[a-1-c] for 1 <= c <= (a-3)/2}, dim (a+3)/2.
    (Found in development: the Krylov space of e_0 is S for generic a; S is checked to be invariant.)"""
    rows = [np.eye(a)[0], np.eye(a)[a - 1], np.eye(a)[(a - 1) // 2]]
    for c in range(1, (a - 1) // 2):
        v = np.zeros(a); v[c] = v[a - 1 - c] = 2 ** -0.5; rows.append(v)
    return np.array(rows) if a > 1 else np.eye(1)


def sym_rate(a):
    n0, n1, s = maps(a); Q = sym_basis(a)
    Y = np.array([step(q, a, n0, n1, s) for q in Q])
    H = Y @ Q.T                                   # restricted matrix in the basis Q (x -> x M)
    inv_err = np.abs(Y - H @ Q).max()             # 0 iff S is invariant
    return H, inv_err, len(Q)


def present_rate(H, d):
    """Largest |eigenvalue| of H among those whose component in e_0 (first basis vector) is nonzero: expand
    e_0 = sum_i c_i l_i over left eigenvectors l_i (unit norm) and drop the dim - d smallest |c_i| (d = Krylov
    dimension). Returns rho, the largest dropped |c| and the smallest kept |c| (gap check), and rho_full."""
    lam, Vl = np.linalg.eig(H.T)                  # columns: left eigenvectors of H (as rows, v H = lam v)
    Vl = Vl / np.linalg.norm(Vl, axis=0)
    u = np.zeros(len(H)); u[0] = 1.0
    c = np.abs(np.linalg.solve(Vl, u.astype(complex)))
    order = np.argsort(c); m = len(H) - d
    drop, keep = order[:m], order[m:]
    return max(abs(lam[keep])), (c[drop].max() if m else 0.0), c[keep].min(), max(abs(lam))


def main():
    a0, a1 = int(sys.argv[1]), int(sys.argv[2])
    print('#', provenance_line()); sys.stdout.flush()
    for a in range(a0 | 1, a1 + 1, 2):
        t = time.time()
        ds = [krylov_rank(a, p) for p in PR]
        d = ds[0]
        H, inv_err, dS = sym_rate(a)
        rho, cdrop, ckeep, rs = present_rate(H, d)
        how = 'S' if d == dS else 'S-minus-%d' % (dS - d)
        res = cdrop / ckeep                            # must be << 1 when eigenvalues are dropped
        if d <= 60:                                    # cross-check by Arnoldi where it is accurate
            ra, resa, _ = arnoldi_rate(a, d); how += ' arnoldi_diff=%.1e' % abs(ra - rho)
        print('KRY a=%d bin=%s len=%d ones=%d d=%d d_p2=%d dimS=%d d/a=%.4f rho*=%.10f eff*=%.6f gamma*=%.6f method=%s drop/keep=%.1e S_inv_err=%.1e rhoS=%.10f (%.1fs)' % (
            a, bin(a)[2:], a.bit_length(), bin(a).count('1'), d, ds[1], dS, d / a, rho, np.log2(rho), np.log2(rho) - 1, how, res, inv_err, rs, time.time() - t))
        sys.stdout.flush()


if __name__ == '__main__':
    main()
