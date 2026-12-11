"""Exp 359: Hardy-Littlewood prediction of the first three cumulants of N = #{primes in (x, x+H]}.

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
import os, sys, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto
from primelab.gaptail import tail_const

BIN = os.path.join(HERE, '../../lib/primelab/hlsums')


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
