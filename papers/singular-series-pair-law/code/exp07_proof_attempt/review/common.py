"""Referee's own helpers. Independent of cusp.py / an.py / ssum*.c."""
import numpy as np
import mpmath as mp


def primes_upto(n):
    """Odd-only numpy sieve; returns int64 array of primes <= n."""
    n = int(n)
    if n < 2:
        return np.array([], dtype=np.int64)
    size = (n - 1) // 2  # index i <-> 2i+3
    s = np.ones(size, dtype=bool)
    i = 0
    lim = int(n ** 0.5)
    while 2 * i + 3 <= lim:
        if s[i]:
            p = 2 * i + 3
            s[(p * p - 3) // 2::p] = False
        i += 1
    out = np.nonzero(s)[0].astype(np.int64) * 2 + 3
    return np.concatenate(([2], out))


def tail_sum(F, X):
    """sum_{p>X} F(p) ~ int_X^inf F(t)/ln t dt, F an mpmath-callable, F=O(t^-a), a>1."""
    lx = mp.log(X)
    f = lambda u: F(mp.e ** u) * mp.e ** u / u
    return mp.quad(f, [lx, lx + 5, lx + 20, lx + 80, lx + 400])
