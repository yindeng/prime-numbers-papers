"""Tests for primelab/hlsums (exp 253's sums253.c, moved by exp 258)."""
import os, subprocess, itertools
import numpy as np
from primelab.sieve import primes_upto
from primelab.gaptail import tail_const

LIB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(LIB)
BIN = os.path.join(LIB, 'primelab', 'hlsums')


def consts(ms, y=10**7):
    big = primes_upto(y); b5 = big[big >= 5]
    return [repr(float(tail_const(m, b5))) for m in ms]


def run(kmax, ms):
    out = subprocess.run([BIN, str(kmax)] + consts(ms), check=True, capture_output=True, text=True).stdout
    return [line.split() for line in out.strip().split('\n')]


def brute(D, ps):
    v = 1.0
    for l in ps:
        nu = len({x % l for x in D}); v *= (1 - nu / l) / (1 - 1 / l) ** len(D)
    return v


def test_matches_exp253_recorded_output():
    """Exp 253's sums253_out.txt (constants from primes <= 2e8): same rows for k <= 200 when run with them."""
    rec = [l.split() for l in open(os.path.join(ROOT, 'code/exp253_third_cumulant/sums253_out.txt')) if not l.startswith('#')]
    out = subprocess.run([BIN, '200', '0.880215754451539', '0.63516635458056', '0.307494878735368'],
                         check=True, capture_output=True, text=True).stdout.strip().split('\n')
    for a, b in zip(rec[:100], out):
        assert np.allclose([float(x) for x in a], [float(x) for x in b.split()], rtol=1e-14, atol=0)


def test_t4_brute():
    rows = run(30, (2, 3, 4)); ps = primes_upto(10**5)
    for r in rows:
        k = int(r[0])
        ref4 = sum(brute((0, a, b, k), ps) for a, b in itertools.combinations(range(2, k, 2), 2))
        assert abs(float(r[3]) - ref4) <= 1e-4 * max(ref4, 1e-12)


def test_t5_option_brute_and_first_columns_unchanged():
    big = primes_upto(10**7)
    c = consts((2, 3, 4)) + [repr(float(tail_const(5, big[big >= 7])))]
    out5 = subprocess.run([BIN, '30'] + c, check=True, capture_output=True, text=True).stdout.strip().split('\n')
    out4 = subprocess.run([BIN, '30'] + c[:3], check=True, capture_output=True, text=True).stdout.strip().split('\n')
    ps = primes_upto(10**5)
    for a, b in zip(out5, out4):
        f = a.split(); assert f[:4] == b.split()
        k = int(f[0])
        ref5 = sum(brute((0, x, y, z, k), ps) for x, y, z in itertools.combinations(range(2, k, 2), 3))
        assert abs(float(f[4]) - ref5) <= 1e-4 * max(ref5, 1e-12)
