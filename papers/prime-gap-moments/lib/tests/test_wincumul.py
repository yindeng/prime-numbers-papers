"""Tests for primelab.wincumul (exp 359's model359.py, moved by exp 361) and primelab/wincount (exp 359's diag359.c)."""
import os, subprocess, itertools
import numpy as np
import mpmath as mp
from primelab import wincumul as w
from primelab.sieve import primes_upto

LIB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(LIB)


def test_reproduces_exp359_table():
    """P, R3 and the HL columns of exp 359's registered pred359_table.txt (H = 30, 100 at X = 1e9)."""
    k, T2, T3, _ = w.series_tables(120, y=10**7)
    rows = [l for l in open(os.path.join(ROOT, 'code/exp359_third_cumulant/pred359_table.txt')) if l.startswith('1e+09')]
    for l in rows[:2]:
        a, b, c, d = [p.split() for p in l.split('|')]
        H = int(a[2]); P, R3 = w.PR(H, k, T2, T3)
        assert abs(float(P) - float(b[0])) < 1e-4 and abs(float(R3) - float(b[1])) < 1e-3
        m = w.mixture(H, 10**9, 10**8, P, R3)
        assert abs(float(m['c3'] / m['c1']) - float(c[2])) < 2e-6


def test_order4_brute_and_consistency():
    """Sigma_4 against a brute product over all ordered 4-tuples (H = 12); mixture4 orders 1-3 agree with mixture."""
    H = 12; ps = primes_upto(10**5)
    def S(D):
        v = 1.0
        for l in ps:
            nu = len({x % l for x in D}); v *= (1 - nu / l) / (1 - 1 / l) ** len(D)
        return v
    ref4 = sum(S(t) for t in itertools.permutations(range(1, H + 1), 4))
    k, T2, T3, T4, _ = w.series_tables4(20, y=10**7)
    S2, S3, S4 = w.ordered_sums4(H, k, T2, T3, T4)
    assert abs(float(S4) / ref4 - 1) < 1e-4
    kk, a2, a3, _ = w.series_tables(20, y=10**7); P, R3 = w.PR(H, kk, a2, a3)
    m3 = w.mixture(H, 10**9, 10**8, P, R3); m4 = w.mixture4(H, 10**9, 10**8, S2, S3, S4, n=2001)
    for key in ('c1', 'c2', 'c3'):
        assert abs(float(m4[key]) - float(m3[key])) <= 1e-9 * max(1.0, abs(float(m3[key])))


def test_uncorrelated_gives_binomial():
    """If every singular series is 1, the count is binomial: c_k = (-1)^(k-1) (k-1)! H u^k at a single height."""
    with mp.workdps(40):
        H = 50; Hm = mp.mpf(H)
        S2, S3, S4 = Hm*(Hm-1), Hm*(Hm-1)*(Hm-2), Hm*(Hm-1)*(Hm-2)*(Hm-3)
        m = w.mixture4(H, 10**9, 0, S2, S3, S4, n=3)
        u = 1 / mp.log(mp.mpf(10**9) + Hm / 2)
        for kk, f in ((2, -1), (3, 2), (4, -6)):
            assert abs(m['c%d' % kk] / (f * Hm * u**kk) - 1) < mp.mpf(10)**-25


def test_wincount_vs_numpy():
    BIN = os.path.join(LIB, 'primelab', 'wincount')
    X, R = 10**6, 2 * 10**5
    out = subprocess.run([BIN, str(X), str(R), '3', '1', '30,101'], capture_output=True, text=True, check=True).stdout
    got = {}
    for l in out.strip().split('\n'):
        v = list(map(int, l.split())); got.setdefault(v[0], np.zeros(5, dtype=object)); got[v[0]] += np.array(v[2:], dtype=object)
    p = primes_upto(X + R + 200); isp = np.zeros(X + R + 202, dtype=np.int64); isp[p] = 1
    c = np.concatenate([[0], np.cumsum(isp)])
    for H in (30, 101):
        xs = np.arange(X, X + R); N = (c[xs + H + 1] - c[xs + 1]).astype(object)
        assert list(got[H]) == [len(N), N.sum(), (N**2).sum(), (N**3).sum(), (N**4).sum()]
