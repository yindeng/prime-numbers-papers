"""Tests for primelab.parallelogram (moved from exp177 delta177.py): S4_odd against a brute-force Euler product, and
exp 177's recorded sums at N = 5000."""
import math
import numpy as np
from primelab.parallelogram import tables, c4, s4_odd
from primelab.sieve import primes_upto

def brute(k, e, L=10**6):
    tot = 0.0
    for l in primes_upto(L)[1:]:
        l = int(l); nu = len({0, k % l, e % l, (k + e) % l})
        tot += math.log1p(-nu / l) - 4 * math.log1p(-1 / l) if nu < l else -math.inf
    return math.exp(tot)

def test_s4_vs_brute_force():
    A, B, Cf, F = tables(4000); C4 = c4(10**6)
    for k, es in ((2, [4, 6, 10, 30, 32]), (6, [12, 18, 210, 30]), (30, [42, 60, 90, 1050]), (210, [420, 330, 1000])):
        v = s4_odd(k, np.array(es), A, B, Cf, C4)
        for e, x in zip(es, v):
            assert abs(x - brute(k, e)) < 1e-9 * max(1.0, x)

def test_exp177_recorded_N5000():
    # delta177_out.txt: N=5000: sum S4=1.6640e+07 (2*8*sum), Delta/N = -12.8... checked to the printed digits
    N = 5000; A, B, Cf, F = tables(2 * N); C4 = c4()
    from primelab.linear2 import C2
    tot = s4 = 0.0
    for k in range(2, N, 2):
        e = np.arange(k + 2, N - 1 - k, 2)
        if len(e) == 0: break
        S4 = s4_odd(k, e, A, B, Cf, C4); tot += (S4 - (C2 * F[k]) ** 2).sum(); s4 += S4.sum()
    d = 2 * 8 * tot
    assert abs(d - (-64245.0)) < 0.1                     # delta177_out.txt: N=5000: Delta=-64245.0
    assert abs(2 * 8 * s4 / 2.8385e7 - 1) < 2e-5          # sum S4=2.8385e+07
