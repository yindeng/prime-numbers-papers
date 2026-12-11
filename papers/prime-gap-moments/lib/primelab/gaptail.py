"""Tail of the prime-gap distribution: Hardy-Littlewood singular-series sums and data readers.

Moved from exp 252 (`model252.py`: tail_const, singular_tables, cumulant_sums; `grade252.py`:
read_oes, read_census, model_count_range) by exp 253. Logic unchanged; signatures generalised:
singular_tables takes tmax, b, y (exp 252 used 1500, 1500, 2e8), read_census takes a path,
model_count_range takes the ln P function as an argument.

For a prime p with L = ln p and N = #primes among p+1..p+t-1 (gap >= t <=> N = 0):
  ln P(N=0) = -kappa1 + kappa2/2 - kappa3/6 + ...,  kappa1 = A/L,  kappa2 = (Cn - Q)/L^2.
"""
import gzip, re
import numpy as np
from .sieve import primes_upto


def tail_const(nu, ps):
    """prod over primes l in ps of (1-nu/l)/(1-1/l)^nu, plus analytic remainder beyond max(ps)."""
    l = ps.astype(np.float64)
    s = np.sum(np.log1p(-nu / l) - nu * np.log1p(-1.0 / l))
    Ymax = float(ps[-1]); c2 = (nu - nu * nu) / 2.0
    s += c2 / (Ymax * np.log(Ymax))
    return np.exp(s)


def singular_tables(tmax=1500, b=1500, y=2 * 10**8):
    """C2, C3' = prod_{l>=5}(1-3/l)/(1-1/l)^3, even ks = 2..tmax-2, S2(k), S3(0,k,k') matrix.
    Exact local factors for primes 3 <= l <= b (b >= tmax-2 needed for S3)."""
    big = primes_upto(y)
    C2 = tail_const(2, big[big >= 3])
    C3 = tail_const(3, big[big >= 5])
    ks = np.arange(2, tmax - 1, 2)
    S2 = np.full(ks.size, 2.0 * C2)
    for l in primes_upto(tmax)[1:]:
        S2[ks % l == 0] *= (l - 1) / (l - 2)
    K = ks[:, None]; Kp = ks[None, :]
    logS3 = np.full((ks.size, ks.size), np.log(4.0) + np.log(C3))
    for l in primes_upto(b)[1:]:
        a = K % l; bb = Kp % l
        nu = 1 + (a != 0) + ((bb != 0) & (bb != a))
        f = (1 - nu / l) / (1 - 1 / l) ** 3
        if l == 3:
            logS3 = logS3 + np.log(np.where(f > 0, f, 1e-300))
        else:
            f3 = (1 - 3 / l) / (1 - 1 / l) ** 3
            logS3 = logS3 + np.log(f / f3)
    S3 = np.exp(logS3)
    S3[S3 < 1e-200] = 0.0
    return C2, C3, ks, S2, S3


def cumulant_sums(ks, S2, S3):
    """For each even t = ks[i]+2: A = sum S2, Q = sum S2^2, Cn = sum_{k!=k'} (S3 - S2 S2), over k <= t-2."""
    M = S3 - np.outer(S2, S2)
    np.fill_diagonal(M, 0.0)
    cm = M.cumsum(0).cumsum(1)
    n = ks.size
    A = np.cumsum(S2); Q = np.cumsum(S2 ** 2); Cn = cm[np.arange(n), np.arange(n)]
    return ks + 2, A, Q, Cn


def model_count_range(lnP, t, u0, u1, n=2001):
    """sum over primes in [u0,u1) of P(gap >= t | ln u), primes with density 1/ln u (trapezoid in v = ln u).
    lnP(t, L) returns ln P for an array L."""
    v = np.linspace(np.log(u0), np.log(u1), n)
    yv = np.exp(v) / v * np.exp(lnP(t, v))
    return float(np.sum((yv[1:] + yv[:-1]) / 2 * np.diff(v)))


def read_oes(path):
    """Oliveira e Silva's t0.txt.gz (gap counts below 4e18): returns t -> #gaps >= t."""
    N = {}
    for line in gzip.open(path, 'rt'):
        m = re.match(r'\s*(\d+)\*?\s+\S+\s+(\d+)', line)
        if m: N[int(m.group(1))] = int(m.group(2))
    g = np.array(sorted(N)); c = np.array([N[k] for k in g])
    return lambda t: int(c[g >= t].sum())


def read_census(path):
    """Exp 252 census file ('S sub g count' lines): {sub: {g: count}}."""
    sub = {}
    for line in open(path):
        if line.startswith('S '):
            _, s, g, n = line.split(); sub.setdefault(int(s), {})[int(g)] = int(n)
    return sub
