"""Window cumulants of prime counts in (x, x+H] from exact Hardy-Littlewood series.

Origin: exp 359 `model359.py` (series_tables, window_sums, PR, factorial_moments, cumulants_from_F, mixture),
moved unchanged by exp 361 (imports made package-relative); exp 361 adds the fourth order below
(series_tables4, ordered_sums4, PR4, mixture4; mpmath at 40 digits).

Exp 359 docstring:
Exp 359: Hardy-Littlewood prediction of the first three cumulants of N = #{primes in (x, x+H]}.

Exact 2- and 3-point singular-series sums from lib hlsums (exp 253, moved by exp 258):
  T2[k] = S(0,k),  T3[k] = sum_{0<k1<k} S(0,k1,k)   (even k; odd differences give S = 0).
Window sums over positions 1..H (ordered, distinct):
  P  = sum_{a!=b} S0(a,b)         = 2 sum_k (H-k) (T2[k] - 1_{k even? see below})
  R3 = sum_{a,b,c distinct} S0(a,b,c)
with S0(a,b) = S(a,b) - 1 and S0(a,b,c) = S(a,b,c) - S(a,b) - S(a,c) - S(b,c) + 2.
Note S0 sums run over ALL pairs/triples, including those with odd differences (S = 0 there, S0 != 0).
Factorial cumulants with density u = 1/log x:  c1 = Hu,  c2 = u^2 (P - H),  c3 = u^3 (R3 - 6P + 2H).
Pair-only null (no connected 3-point correlation): R3 -> 0.
Mixture over the windows of a range [X, X+R): factorial moments averaged over x, then converted."""
import os, subprocess
import numpy as np
from .sieve import primes_upto
from .gaptail import tail_const

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'hlsums')


def series_tables(kmax, y=2 * 10**8):
    big = primes_upto(y); b5 = big[big >= 5]
    Cs = [tail_const(m, b5) for m in (2, 3, 4)]
    out = subprocess.run([BIN, str(kmax)] + [repr(float(c)) for c in Cs], check=True,
                         capture_output=True, text=True).stdout
    a = np.array([[float(v) for v in l.split()] for l in out.split('\n') if l.strip()], dtype=np.longdouble)
    return a[:, 0].astype(int), a[:, 1], a[:, 2], out


def window_sums(H, k, T2, T3):
    """Return (Sigma2, Sigma3): ordered sums of S over distinct pairs / triples of positions 1..H."""
    m = k <= H - 1
    w = (H - k[m]).astype(np.longdouble)
    Sig2 = 2 * np.sum(w * T2[m])          # ordered pairs
    Sig3 = 6 * np.sum(w * T3[m])          # ordered triples: span k, middle k1
    return Sig2, Sig3


def PR(H, k, T2, T3):
    """P and R3 (ordered S0 sums), from Sigma2, Sigma3 by inclusion-exclusion."""
    H = np.longdouble(H)
    Sig2, Sig3 = window_sums(int(H), k, T2, T3)
    P = Sig2 - H * (H - 1)
    # Sigma3 = H(H-1)(H-2) + 3(H-2) P + R3
    R3 = Sig3 - H * (H - 1) * (H - 2) - 3 * (H - 2) * P
    return P, R3


def factorial_moments(H, u, P, R3, null=False):
    H = np.longdouble(H); u = np.longdouble(u)
    R = 0 if null else R3
    F1 = H * u
    F2 = u**2 * (H * (H - 1) + P)
    F3 = u**3 * (H * (H - 1) * (H - 2) + 3 * (H - 2) * P + R)
    return F1, F2, F3


def cumulants_from_F(F1, F2, F3):
    c1 = F1; c2 = F2 - F1**2; c3 = F3 - 3 * F2 * F1 + 2 * F1**3
    k1 = c1; k2 = c2 + c1; k3 = c3 + 3 * c2 + c1
    return dict(c1=c1, c2=c2, c3=c3, k1=k1, k2=k2, k3=k3)


def mixture(H, X, R, P, R3, null=False, n=2001):
    """Model cumulants pooled over windows (x, x+H], x uniform in [X, X+R); u = 1/log(x + H/2)."""
    xs = np.linspace(X, X + R, n) + H / 2
    us = 1 / np.log(xs.astype(np.float64))
    Fs = np.array([factorial_moments(H, u, P, R3, null) for u in us], dtype=np.longdouble)
    wt = np.full(n, 1.0); wt[0] = wt[-1] = 0.5; wt /= wt.sum()      # trapezoid
    F = (Fs * wt[:, None].astype(np.longdouble)).sum(0)
    return cumulants_from_F(*F)


# ---- fourth order (new, exp 361) ----
import mpmath as _mp


def series_tables4(kmax, y=2 * 10**8):
    """k, T2, T3, T4 as mpmath numbers parsed from hlsums' 21-digit output (no float64 rounding), and the raw output."""
    big = primes_upto(y); b5 = big[big >= 5]
    Cs = [tail_const(m, b5) for m in (2, 3, 4)]
    out = subprocess.run([BIN, str(kmax)] + [repr(float(c)) for c in Cs], check=True,
                         capture_output=True, text=True).stdout
    with _mp.workdps(40):
        rows = [[_mp.mpf(v) for v in l.split()] for l in out.split('\n') if l.strip()]
    k = [int(r[0]) for r in rows]
    return k, [r[1] for r in rows], [r[2] for r in rows], [r[3] for r in rows], out


def ordered_sums4(H, k, T2, T3, T4):
    """Sigma_j = ordered sums of S over distinct j-tuples of positions 1..H (j = 2, 3, 4); mpmath, 40 digits."""
    with _mp.workdps(40):
        s2 = s3 = s4 = _mp.mpf(0)
        for kk, a, b, c in zip(k, T2, T3, T4):
            if kk > H - 1: break
            w = H - kk; s2 += w * a; s3 += w * b; s4 += w * c
        return 2 * s2, 6 * s3, 24 * s4


def PR4(H, k, T2, T3, T4):
    """P, R3, R4: ordered sums of S0 (Moebius-inverted singular series) over distinct pairs, triples, quadruples."""
    with _mp.workdps(40):
        S2, S3, S4 = ordered_sums4(H, k, T2, T3, T4); H = _mp.mpf(H)
        P = S2 - H * (H - 1)
        R3 = S3 - H * (H - 1) * (H - 2) - 3 * (H - 2) * P
        R4 = S4 - H * (H - 1) * (H - 2) * (H - 3) - 6 * (H - 2) * (H - 3) * P - 4 * (H - 3) * R3
        return P, R3, R4


def mixture4(H, X, R, S2, S3, S4, n=401, drop=0):
    """Pooled factorial and ordinary cumulants (orders 1-4) over windows (x, x+H], x uniform in [X, X+R),
    u = 1/log(x + H/2); S2, S3, S4 from ordered_sums4. drop = 3: set the connected 4-point part to zero
    (pairs-and-triples-only null: S4 replaced by its value with S0_4 = 0); drop = 0: full HL."""
    with _mp.workdps(40):
        Hm = _mp.mpf(H)
        if drop == 3:
            P = S2 - Hm * (Hm - 1); R3 = S3 - Hm * (Hm - 1) * (Hm - 2) - 3 * (Hm - 2) * P
            S4 = Hm * (Hm - 1) * (Hm - 2) * (Hm - 3) + 6 * (Hm - 2) * (Hm - 3) * P + 4 * (Hm - 3) * R3
        F = [_mp.mpf(0)] * 4
        for i in range(n):
            x = _mp.mpf(X) + _mp.mpf(R) * i / (n - 1) + Hm / 2
            u = 1 / _mp.log(x); w = _mp.mpf(0.5 if i in (0, n - 1) else 1) / (n - 1)
            for j, s in enumerate((Hm, S2, S3, S4)):
                F[j] += w * u ** (j + 1) * s
        F1, F2, F3, F4 = F
        c1 = F1; c2 = F2 - F1**2; c3 = F3 - 3 * F2 * F1 + 2 * F1**3
        c4 = F4 - 4 * F3 * F1 - 3 * F2**2 + 12 * F2 * F1**2 - 6 * F1**4
        k2 = c2 + c1; k3 = c3 + 3 * c2 + c1; k4 = c4 + 6 * c3 + 7 * c2 + c1
        return dict(c1=c1, c2=c2, c3=c3, c4=c4, k1=c1, k2=k2, k3=k3, k4=k4)
