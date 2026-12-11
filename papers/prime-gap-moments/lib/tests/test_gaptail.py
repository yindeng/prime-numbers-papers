"""Tests for primelab.gaptail (exp 252's singular-series sums and readers, moved by exp 253)."""
import os
import numpy as np
from primelab.gaptail import singular_tables, cumulant_sums, model_count_range, read_census

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def test_exp252_recorded_values():
    # exp 252 model252_out.txt: C2 0.660161815839, C3' 0.635166354581; t=1000: A 994.321, Q 2269.62, Cn -5996.22
    C2, C3, ks, S2, S3 = singular_tables(1500, 1500, 2 * 10**8)
    assert abs(C2 - 0.660161815839) < 2e-12 and abs(C3 - 0.635166354581) < 2e-12
    ts, A, Q, Cn = cumulant_sums(ks, S2, S3)
    i = np.searchsorted(ts, 1000)
    assert abs(A[i] - 994.321) < 1e-3 and abs(Q[i] - 2269.62) < 1e-2 and abs(Cn[i] + 5996.22) < 1e-2


def test_s3_against_direct_product():
    C2, C3, ks, S2, S3 = singular_tables(60, 60, 10**6)
    from primelab.sieve import primes_upto
    ps = primes_upto(10**6)
    for k, kp in [(2, 6), (4, 10), (6, 12), (2, 4), (10, 40)]:
        v = 1.0
        for l in ps:
            nu = len({0, k % l, kp % l})
            v *= (1 - nu / l) / (1 - 1 / l) ** 3
        i, j = list(ks).index(k), list(ks).index(kp)
        assert abs(S3[i, j] - v) < 1e-5 * max(1, v)


def test_model_count_constant():
    # P = 1: count = integral du/ln u over [u0,u1)
    c = model_count_range(lambda t, L: np.zeros_like(L), 10, 1e6, 2e6, 2001)
    from mpmath import li
    assert abs(c - float(li(2e6) - li(1e6))) < 1e-6 * c


def test_read_census_total():
    p = os.path.join(ROOT, 'code/exp252_gap_tail_model/census252_h11.txt')
    sub = read_census(p)
    assert sum(n for s in sub.values() for n in s.values()) == 3889050246
