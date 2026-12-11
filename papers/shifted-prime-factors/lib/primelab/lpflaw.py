"""Readers and theory for the largest-prime-factor output of shiftomega/shiftlaw ('+lpf' modes).
Moved from exp236 `ana236.py` (`dickman`, `hist`, `dens`; logic unchanged); `table` and `K_shift` new in exp237.

  hist(fn, col): the 'L' histogram of u = log P+(p+a)/log p (NB = 1000 bins + bin 1000 for p+a prime),
                 col 0 = model, 1 = base, 2 = data.
  dens(H, c):    share with u > c (bins >= round(1000 c)).
  dickman(u):    Dickman rho by the delay equation on a grid (u <= 10).
  K_shift(a):    second-order constant of the share with P+(p+a) > p^c for 1/2 <= c <~ 0.85 (exps 236, 237):
                 delta_a(c) = log(1/c) + K_a/log x,  K_a = gamma + sum_{l | a} log l/(l-1) - sum_{l !| a} log l/(l-1)^2
                 = gamma - 1.2269688... + sum_{l | a} l log l/(l-1)^2   (1.2269688 = sum_l log l/(l-1)^2, OEIS A345308).
  table(fn):     the Omega/omega table rows {k: [MO, Mw, BO, Bw(, PO, Pw)]} (single band)."""
import math
import numpy as np
from .sieve import primes_upto

NB = 1000
GAMMA = 0.57721566490153286


def dickman(u, n=200000):
    if u <= 1: return 1.0
    h = 10.0 / n; g = np.arange(n + 1) * h; r = np.ones(n + 1)
    k = int(round(1 / h))
    for i in range(k + 1, n + 1):
        r[i] = r[i - 1] - h * 0.5 * (r[i - 1 - k] / g[i - 1] + r[i - k] / g[i])
    return float(np.interp(u, g, r))


def hist(fn, col):
    H = np.zeros(NB + 1)
    for line in open(fn):
        if line.startswith('L '):
            a = line.split(); H[int(a[2])] += float(a[3 + col])
    return H


def dens(H, c):
    return H[int(round(c * NB)):].sum() / H.sum()


def table(fn):
    T = {}
    for line in open(fn):
        if line.startswith('#') or line.startswith('L ') or not line.strip(): continue
        a = line.split(); T[int(a[1])] = [float(v) for v in a[2:]]
    return T


_PR = {}   # prime tables keyed by cutoff (review): a single cache ignored P)


def K_shift(a, P=10 ** 7):
    if P not in _PR: _PR[P] = primes_upto(P).astype(float)
    pr = _PR[P]
    a = abs(int(a)); d = np.array([a % int(l) == 0 for l in pr])
    tail = 1.0 / P   # sum_{l > P} log l / l^2 ~ 1/P
    return GAMMA + float((np.log(pr[d]) / (pr[d] - 1)).sum()) - float((np.log(pr[~d]) / (pr[~d] - 1) ** 2).sum()) - tail
