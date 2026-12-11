"""Exp 126: the plain singular-series HL limit of pred126.txt (Q1-Q3).

V_HL(theta) = lim [1 - rho(x) + rho(x) S(x^theta)],  S(Y) = 2 sum_{0<j<Y} (1 - j/Y)(Sing(j) - 1),
Sing(j) = prod_p E_p[f(p^v(n)) f(p^v(n+j))] / E_p[f]^2 (exact two-point local law), rho(x) = K (log x)^-kappa (1 + o(1)),
K = H_f^2 Gamma(z^2) / (Gamma(z)^2 H_{f^2}).  Since rho -> 0 the limit is 1 - C_z theta^kappa with
C_z = K lim_{Y->oo} -S(Y)/(log Y)^kappa; the limit in Y is extrapolated from Y <= 1e7 (fit in 1/log Y).
f = d_z (f(p^k) = (z)_k/k!) or z^Omega (f(p^k) = z^k).
"""
import os, sys, json
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto

KMAX = 80


def fvals(kind, z):
    if kind == 'dz':
        return np.array([float(mp.rf(z, k) / mp.factorial(k)) for k in range(KMAX)])
    return np.array([z ** k for k in range(KMAX)])


def local(p, f):
    """E1 and the two-point E(e) for e = 0..emax (j with v_p(j) = e)."""
    w = (1 - 1 / p) * p ** -np.arange(KMAX, dtype=float)
    E1 = np.sum(w * f)
    out = []
    e = 0
    while p ** e < 1e8 * p and e < KMAX // 2:
        head = np.sum(w[:e] * f[:e] ** 2)
        tail = (1 - 2 / p) * f[e] ** 2 + 2 * f[e] * np.sum(w[1:KMAX - e] * f[e + 1:KMAX])
        out.append(head + p ** -e * tail)
        e += 1
    return E1, np.array(out)


def lag_sums(kind, z, Y):
    f = fvals(kind, z)
    ps = primes_upto(Y)
    logbase = 0.0
    S = np.ones(Y)
    for p in ps:
        p = int(p)
        E1, E = local(p, f)
        r = E / E1 ** 2
        logbase += np.log(r[0])
        pe, e = p, 1
        while pe < Y:
            S[pe::pe] *= r[e] / r[e - 1]
            pe *= p; e += 1
    # primes above Y never divide j < Y: base factor r_p(0) = 1 - kappa_p/p^2 + ..., tail ~ -(z-1)^2 / (Y log Y)
    logbase += -(z - 1) ** 2 / (Y * np.log(Y))
    S *= np.exp(logbase)
    return S


def K_const(kind, z):
    f = fvals(kind, z)
    lHf = lHf2 = 0.0
    for p in primes_upto(10 ** 6):
        p = float(p)
        pk = p ** -np.arange(KMAX, dtype=float)
        lHf += np.log(np.sum(f * pk)) + z * np.log(1 - 1 / p)
        lHf2 += np.log(np.sum(f ** 2 * pk)) + z * z * np.log(1 - 1 / p)
    return float(np.exp(2 * lHf - lHf2) * mp.gamma(z * z) / mp.gamma(z) ** 2)


if __name__ == '__main__':
    print(provenance_line())
    Ymax = 10 ** 7
    res = {}
    for kind, z in [('dz', 0.5), ('dz', 0.75), ('dz', 1.25), ('dz', 2.0), ('zO', 0.5), ('zO', 0.75), ('zO', 1.25)]:
        kap = (z - 1) ** 2
        S = lag_sums(kind, z, Ymax)
        K = K_const(kind, z)
        Ys = np.unique(np.logspace(3, 7, 17).astype(int))
        A = []
        for Y in Ys:
            j = np.arange(1, Y)
            A.append(-2 * np.sum((1 - j / Y) * (S[1:Y] - 1)) / np.log(Y) ** kap)
        A = np.array(A); L = np.log(Ys)
        X = np.vstack([np.ones_like(L), 1 / L, 1 / L ** 2]).T
        a0 = np.linalg.lstsq(X, A, rcond=None)[0][0]
        a0_lin = np.linalg.lstsq(X[:, :2], A, rcond=None)[0][0]
        an = float(mp.gamma(z * z) / (mp.gamma(z) ** 2 * mp.gamma(1 + kap)))
        res[f'{kind}_{z}'] = dict(K=K, A_Y=A.tolist(), Ys=Ys.tolist(), C_quad=K * a0, C_lin=K * a0_lin, C_analytic=an)
        print(f'{kind} z={z}: K={K:.5f}  A(1e3..1e7)={A[0]:.4f}..{A[-1]:.4f}  C_z = {K * a0:.4f} (quad fit), '
              f'{K * a0_lin:.4f} (linear fit);  Gamma(z^2)/(Gamma(z)^2 Gamma(1+kappa)) = {an:.4f}')
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'plain126.json'), 'w'), indent=1)
