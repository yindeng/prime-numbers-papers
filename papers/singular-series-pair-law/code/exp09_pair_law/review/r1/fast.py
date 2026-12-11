"""numpy helpers: inverse tables, prefix sums of F(n) = 1_{(n,q)=1} e(a nbar/q)."""
import numpy as np, math
from common import factor

def phi(q):
    r = q
    for p in factor(q): r = r // p * (p - 1)
    return r

def modpow(x, k, q):
    x = np.asarray(x, dtype=np.int64) % q
    r = np.ones_like(x)
    while k:
        if k & 1: r = (r * x) % q
        x = (x * x) % q
        k >>= 1
    return r

def inv_mod(x, q):
    """vectorised inverse mod q (q < 3e9); returns (inv, coprime mask)"""
    x = np.asarray(x, dtype=np.int64) % q
    if q == 1:
        return np.zeros_like(x), np.ones(x.shape, bool)
    mask = np.gcd(x, q) == 1
    return modpow(x, phi(q) - 1, q), mask

def F_values(a, q, n):
    """F(n) for an int64 array n"""
    inv, mask = inv_mod(n, q)
    ph = ((a % q) * inv) % q
    return np.where(mask, np.exp(2j * np.pi * ph / q), 0)

def S_direct(a, q, A, B):
    if B < A: return 0j
    n = np.arange(A, B + 1, dtype=np.int64)
    return F_values(a, q, n).sum()

class Prefix:
    """prefix sums over one period so that S(a;q;{A..B}) is O(1) and vectorisable"""
    def __init__(self, a, q):
        self.q = q
        f = F_values(a, q, np.arange(q, dtype=np.int64))
        self.P = np.concatenate([[0], np.cumsum(f)])   # P[k] = sum_{0<=n<k} F(n)
        self.full = self.P[q]
    def upto(self, x):
        """sum_{0 <= n < x} F(n) for integer array x (may be negative: sum_{x<=n<0} negated)"""
        x = np.asarray(x, dtype=np.int64)
        k, r = np.divmod(x, self.q)
        return k * self.full + self.P[r]
    def S(self, A, B):
        return self.upto(np.asarray(B) + 1) - self.upto(A)
