"""Exp 252 models of P(gap >= t | L = ln p) for a prime p (definitions in pred252.txt).

  M1, M2   : factorial-cumulant expansion of Hardy-Littlewood, first and second order
  naive    : exp(-t/L);  parity: (1-2/L)^(t/2-1)
  sieve(z) : odd n coprime to P(z), survivors prime independently with prob theta_z/L

Writes model252_tables.npz (per-t sums) and prints checks.  Usage: python3 model252.py
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto

TMAX = 1500                      # largest threshold t used anywhere (even); k <= TMAX-2
B = TMAX                         # exact local factors for primes 3 <= l <= B
Y = 2 * 10**8                    # tail products computed exactly up to Y, analytic beyond


def tail_const(nu, ps):
    """prod over primes l in ps of (1-nu/l)/(1-1/l)^nu, plus analytic remainder beyond max(ps).
    log factor = sum_m [ -nu^m + nu ] / (m l^m)  (expansion of log(1-nu/l) - nu log(1-1/l))."""
    l = ps.astype(np.float64)
    s = np.sum(np.log1p(-nu / l) - nu * np.log1p(-1.0 / l))
    # remainder: sum_{l > Ymax} c2 / l^2 with c2 = (nu - nu^2)/2, sum_{l>Y} 1/l^2 ~ 1/(Y ln Y)
    Ymax = float(ps[-1]); c2 = (nu - nu * nu) / 2.0
    s += c2 / (Ymax * np.log(Ymax))
    return np.exp(s)


def singular_tables():
    big = primes_upto(Y)
    C2 = tail_const(2, big[big >= 3])                  # twin constant
    C3 = tail_const(3, big[big >= 5])                  # prod_{l>=5} (1-3/l)/(1-1/l)^3
    ks = np.arange(2, TMAX - 1, 2)                     # even k = 2 .. TMAX-2
    # S2(k) = 2 C2 prod_{l | k, l > 2} (l-1)/(l-2)
    S2 = np.full(ks.size, 2.0 * C2)
    for l in primes_upto(TMAX)[1:]:
        S2[ks % l == 0] *= (l - 1) / (l - 2)
    # S3(0,k,k') = 4 * f3(nu_3) * prod_{5<=l<=B} f(nu_l)/f(3) * C3,  f(nu) = (1-nu/l)/(1-1/l)^3
    K = ks[:, None]; Kp = ks[None, :]
    logS3 = np.full((ks.size, ks.size), np.log(4.0) + np.log(C3))
    for l in primes_upto(B)[1:]:
        a = K % l; b = Kp % l
        nu = 1 + (a != 0) + ((b != 0) & (b != a))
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
    """For each even t (index i: t = ks[i]+2), A = sum S2, Q = sum S2^2, Cn = sum_{k!=k'} (S3 - S2 S2)."""
    M = S3 - np.outer(S2, S2)
    np.fill_diagonal(M, 0.0)
    cm = M.cumsum(0).cumsum(1)
    n = ks.size
    A = np.cumsum(S2); Q = np.cumsum(S2 ** 2); Cn = cm[np.arange(n), np.arange(n)]
    ts = ks + 2                                       # gap >= t uses k = 2..t-2
    return ts, A, Q, Cn


def sieve_hist(z, tlist):
    """For each t in tlist: histogram over residues r coprime to P(z) of s_r(t) = #survivors in r+1..r+t-1."""
    ps = primes_upto(z); P = int(np.prod(ps))
    n = np.arange(P + max(tlist) + 1)
    ok = np.ones(n.size, bool)
    for p in ps: ok &= (n % p != 0)
    C = np.concatenate([[0], np.cumsum(ok)])          # C[m] = #survivors in [0, m)
    r = np.nonzero(ok[:P])[0]
    theta = float(np.prod(ps / (ps - 1.0)))
    H = {}
    for t in tlist:
        s = C[r + t] - C[r + 1]                        # survivors in r+1 .. r+t-1
        H[t] = np.bincount(s) / r.size
    return theta, H


BETAS = (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7)
HEIGHTS = (11, 12, 13, 14)
D1_TOP = 4e18


def even_near(v):
    return int(2 * round(v / 2))


def cells():
    """(dataset, beta or None, t). D1 = OeS cumulative; D2_h = census window at 10^h."""
    out = [('D1', b, even_near(b * np.log(D1_TOP) ** 2)) for b in BETAS]
    out += [('D1', None, t) for t in (100, 200, 400, 600, 800, 1000, 1200, 1300)]
    for h in HEIGHTS:
        L = h * np.log(10)
        out += [(f'D2_{h}', b, even_near(b * L * L)) for b in BETAS]
        out += [(f'D2_{h}', None, t) for t in (10, 20, 40)]
    return out


def cell_ts():
    return sorted(set(t for _, _, t in cells()))


def main():
    print(provenance_line())
    C2, C3, ks, S2, S3 = singular_tables()
    print(f"C2 = {C2:.12f} (known 0.660161815846870)")
    print(f"C3' = {C3:.12f}")
    ts, A, Q, Cn = cumulant_sums(ks, S2, S3)
    # checks: sum_{h<=H} S2(h) ~ H - (1/2) ln H + O(1) over all h (S2 = 0 odd); A(t) - (t - ln t /2)
    for t in (100, 400, 1000, 1500):
        i = np.searchsorted(ts, t)
        print(f"t={t}: A={A[i]:.3f}  A-(t-0.5ln t)={A[i]-(t-0.5*np.log(t)):.3f}  Q={Q[i]:.2f} "
              f"Q/(t/2)={Q[i]/(t/2):.4f}  Cn={Cn[i]:.2f}  Cn/(t ln t)={Cn[i]/(t*np.log(t)):.4f}")
    # sieve histograms on the cell thresholds only
    tgrid = cell_ts()
    sv = {}
    for z in (3, 5, 7, 11, 13, 17, 19):
        theta, H = sieve_hist(z, tgrid)
        sv[z] = (theta, H)
        print(f"sieve z={z}: theta={theta:.6f}")
    np.savez_compressed('model252_tables.npz', ts=ts, A=A, Q=Q, Cn=Cn,
                        **{f"sieve{z}_theta": np.array(sv[z][0]) for z in sv},
                        **{f"sieve{z}_t{t}": sv[z][1][t] for z in sv for t in tgrid})


if __name__ == '__main__':
    main()
