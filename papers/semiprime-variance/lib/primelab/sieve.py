"""Sieves for primes and basic arithmetic functions on 0..n (numpy arrays indexed by n)."""
import numpy as np

def primes_upto(n):
    """Primes p <= n, ascending (int64)."""
    if n < 2: return np.empty(0, np.int64)
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n**0.5) + 1):
        if s[i]: s[i*i::i] = False
    return np.nonzero(s)[0].astype(np.int64)

def mobius_upto(n):
    """mu[k] for 0 <= k <= n (int8), with mu[0] = 0."""
    mu = np.ones(n + 1, dtype=np.int8); mu[0] = 0
    for p in primes_upto(n):
        mu[p::p] *= -1
        mu[p*p::p*p] = 0
    return mu

def mangoldt_upto(n):
    """Lambda[k] for 0 <= k <= n (float64): log p if k is a power of a prime p, else 0."""
    lam = np.zeros(n + 1)
    for p in primes_upto(n):
        q = int(p)
        while q <= n:
            lam[q] = np.log(p); q *= int(p)
    return lam
