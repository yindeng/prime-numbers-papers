"""Exp 266: dense admissible tuples in y consecutive integers (greedy sieve).

A set A of integers is admissible if for every prime p it misses some class
mod p; only primes p <= |A| need checking.
"""
import numpy as np


def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.nonzero(s)[0]


PR = primes_upto(200000)


def pi(y):
    return int(np.searchsorted(PR, y, side="right"))


def is_admissible(A):
    """Exact check (implementation 1, numpy)."""
    A = np.asarray(A, dtype=np.int64)
    k = len(A)
    for p in PR:
        if p > k:
            return True
        if len(np.unique(A % p)) == p:
            return False
    return True


def is_admissible_py(A):
    """Exact check (implementation 2, pure Python, independent sieve)."""
    k = len(A)
    p = 2
    while p <= k:
        if all(p % d for d in range(2, int(p ** .5) + 1)):
            if len({a % p for a in A}) == p:
                return False
        p += 1
    return True


def greedy(s, y, B, rng=None, slack=0):
    """Window [s, s+y). Remove class 0 mod p for p <= B, then for larger
    primes p <= |survivors| remove the least occupied class (random choice
    among classes within `slack` of the minimum when rng is given)."""
    A = np.arange(s, s + y, dtype=np.int64)
    for p in PR:
        if p > len(A):
            break
        r = A % p
        if p <= B:
            c = 0
        else:
            cnt = np.bincount(r, minlength=p)
            if rng is None:
                c = int(np.argmin(cnt))
            else:
                ok = np.nonzero(cnt <= cnt.min() + slack)[0]
                c = int(rng.choice(ok))
        A = A[r != c]
    return A


def local_search(A, s, y, iters, rng, temp=0.0, log_every=0):
    """Improve admissible A inside window [s, s+y) by add-and-repair moves.

    Move: add a window point n not in A; for each prime p <= |A|+1 for which
    n's class is the only class mod p that A misses, delete the points of A in
    the least occupied other class mod p. Accept if the size does not drop,
    or (with probability exp(-1/temp)) if it drops by one. Returns the best
    admissible set seen.
    """
    mask = np.zeros(y, bool)
    mask[np.asarray(A) - s] = True
    ps = [int(p) for p in PR if p <= y]
    cnt = {p: np.bincount((np.nonzero(mask)[0] + s) % p, minlength=p) for p in ps}
    zeros = {p: int((cnt[p] == 0).sum()) for p in ps}
    pos = np.arange(y)

    def apply(idx, sign):
        vals = idx + s
        for p in ps:
            np.add.at(cnt[p], vals % p, sign)
            zeros[p] = int((cnt[p] == 0).sum())

    k = int(mask.sum())
    best, bestk = mask.copy(), k
    for it in range(iters):
        n = int(rng.integers(y))
        if mask[n]:
            continue
        v = n + s
        rem = np.zeros(y, bool)
        for p in ps:
            if p > k + 1:
                break
            r = v % p
            if cnt[p][r] == 0 and zeros[p] == 1:
                c = cnt[p].copy(); c[r] = 1 << 30
                m = int(c.min())
                cands = np.nonzero(c == m)[0]
                cc = int(rng.choice(cands))
                rem |= mask & (((pos + s) % p) == cc)
        lost = int(rem.sum())
        delta = 1 - lost
        if delta < 0 and not (temp > 0 and delta == -1 and rng.random() < np.exp(-1 / temp)):
            continue
        ridx = np.nonzero(rem)[0]
        if len(ridx):
            mask[ridx] = False
            apply(ridx, -1)
        mask[n] = True
        apply(np.array([n]), +1)
        k += delta
        # a newly relevant prime p = k (when k grew) is covered by the loop
        # above since p <= k+1 was checked before the move.
        if k > bestk:
            best, bestk = mask.copy(), k
        if log_every and it % log_every == 0:
            print(it, k, bestk, flush=True)
    return np.nonzero(best)[0] + s
