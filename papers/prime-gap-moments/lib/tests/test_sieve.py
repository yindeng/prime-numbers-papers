import numpy as np
from primelab.sieve import primes_upto, mobius_upto, mangoldt_upto

def test_prime_counts():
    # pi(10^k), k = 1..6
    assert [len(primes_upto(10**k)) for k in range(1, 7)] == [4, 25, 168, 1229, 9592, 78498]
    assert len(primes_upto(1)) == 0 and list(primes_upto(2)) == [2]

def test_mobius():
    mu = mobius_upto(10**5)
    assert list(mu[:13]) == [0, 1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0]
    assert int(mu[1:].sum()) == -48          # Mertens M(10^5)
    assert int(mu[1:10001].sum()) == -23     # M(10^4)

def test_mangoldt():
    lam = mangoldt_upto(10**5)
    assert np.isclose(lam[8], np.log(2)) and lam[12] == 0 and np.isclose(lam[9], np.log(3))
    assert abs(lam.sum() - 100051.564) < 1e-3   # psi(10^5), by trial division
