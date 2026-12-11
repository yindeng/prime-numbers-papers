"""Tests for primelab.paracount (moved from exp207 para207.c / common207.py / grade207.py): shape sums against a brute-force
per-N double loop over term pairs (exact identity for RAW, Q, NEAR, S2N, M173), fast path against the reference sieve,
N blocks partitioning the band, and the jackknife on a known case."""
import math
import numpy as np
from primelab.paracount import Tables, BANDS, DEDGES, I, jk, regions
from primelab.sieve import primes_upto
from primelab.linear2 import C2

def _brute(T, N1, N2, z):
    nb, nd = len(BANDS) - 1, len(DEDGES) - 1
    out = np.zeros((nb, nd, 5))            # RAW, Q, NEAR, S2N, M173
    L = 2 * N2
    S2s = lambda d: np.prod([(1 / (1 - 1 / l)) if d % l == 0 else (1 - 2 / l) / (1 - 1 / l) ** 2 for l in map(int, primes_upto(z)[1:])])
    F = lambda d: np.prod([(l - 1) / (l - 2) for l in map(int, primes_upto(d)[1:]) if d % l == 0]) if d > 1 else 1.0
    for n in range(N1, N2, 2):
        P = [int(p) for p in T.pp if p < n / 2]
        for i, p in enumerate(P):
            for q in P[i + 1:]:
                d = q - p; a = int(np.searchsorted(BANDS * n, 1000 * p, side='right')) - 1
                c = int(np.searchsorted(DEDGES, d, side='left')) - 1
                w = T.lam[p] * T.lam[q]
                S2 = 4 * C2 * F(d); m173 = S2 - 4 * S2s(d)
                dl = lambda v: T.lam[v] - T.muz[v]
                out[a, c] += [w * T.lam[n - p] * T.lam[n - q], w * dl(n - p) * dl(n - q), w, w * S2, w * m173]
    return out

def test_identity_vs_brute_force():
    N1, N2, z = 2000, 2200, 13
    T = Tables(N2, z, Lgen=10 ** 6)
    sh = sum(T.run(g, 0, N1, N2) for g in range(2, N2 // 2 + 2, 2))
    br = _brute(T, N1, N2, z)
    for k, name in enumerate(('RAW', 'Q', 'NEAR', 'S2N', 'M173')):
        a, b = sh[:, :, I[name]], br[:, :, k]
        tol = 1e-12 if name in ('RAW', 'Q', 'NEAR') else 1e-5    # brute force truncates the generic products at 1e6
        assert np.abs(a - b).max() <= tol * np.abs(b).max(), name

def test_fast_equals_reference_and_blocks():
    T = Tables(6000, 13, Lgen=10 ** 6)
    for mode, g in ((0, 2), (0, 30), (0, 1002), (1, 4), (1, 2310)):
        a = T.run(g, mode, 4000, 6000, nblk=3, full=True); b = T.run(g, mode, 4000, 6000, nblk=3, full=True, ref=True)
        assert np.abs(a - b).max() <= 1e-12 * np.abs(b).max()
        one = T.run(g, mode, 4000, 6000, full=True)
        assert np.abs(a.sum(0) - one).max() <= 1e-12 * max(np.abs(one).max(), 1e-300)

def test_jackknife_and_regions():
    th, se = jk(np.ones(20), np.ones(20))
    assert th == 1.0 and se == 0.0
    R = regions(10, 12)
    assert R['UP'].sum() == 4 * 12 and R['SHORT'].sum() == 10 * 6 and R['CELL'].sum() == 2
