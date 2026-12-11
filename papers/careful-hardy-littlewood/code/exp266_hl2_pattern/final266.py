"""Exp 266 final: regenerate the violating tuples, check admissibility twice,
compute the singular series and the HL1 estimate of the first occurrence.
Usage: PYTHONPATH=../../lib python3 final266.py   (a few minutes)"""
import sys, math, time
sys.path.insert(0, '.')
import numpy as np
from tuples266 import PR, pi, greedy, local_search, is_admissible, is_admissible_py

ITERS = 400000
YS = [13700, 14000]          # smallest violating y found by scan266, and 14000


def regen(y):
    """Exactly scan266's procedure for one y (same grid, seed, iterations)."""
    best = (0,)
    for B in [int(p) for p in PR if p < 130]:
        for s in range(-y // 2 - 30, -y // 2 + 31, 2):
            k = len(greedy(s, y, B))
            if k > best[0]:
                best = (k, B, s)
    k0, B, s = best
    A = local_search(greedy(s, y, B), s, y, ITERS, np.random.default_rng(y), temp=0.5)
    return A, s, B, k0


def big_primes(lo, hi):
    """Primes in (lo, hi] by segmented sieve."""
    base = PR[PR <= int(hi ** .5) + 1]
    out = []
    seg = 10 ** 7
    a = lo + 1
    while a <= hi:
        b = min(a + seg, hi + 1)
        m = np.ones(b - a, bool)
        for p in base:
            st = max(p * p, ((a + p - 1) // p) * p)
            m[st - a::p] = False
        out.append(np.nonzero(m)[0] + a)
        a = b
    return np.concatenate(out)


def log_singular_series(H, P=2 * 10 ** 8):
    """ln S(H) = sum_p [ln(1 - nu_p/p) - k ln(1 - 1/p)], exact to P, tail estimated."""
    H = np.asarray(H, np.int64)
    k = len(H)
    span = int(H.max() - H.min())
    L = 0.0
    for p in PR[PR <= span]:
        nu = len(np.unique(H % p))
        assert nu < p
        L += math.log1p(-nu / p) - k * math.log1p(-1 / p)
    # primes > span: all k classes distinct, nu_p = k
    ps = np.concatenate([PR[PR > span], big_primes(int(PR[-1]), P)]).astype(float)
    L += float(np.sum(np.log1p(-k / ps) - k * np.log1p(-1 / ps)))
    # tail p > P: leading term -(k^2-k)/2 * sum_{p>P} 1/p^2 ~ -(k^2-k)/(2 P ln P)
    L += -(k * k - k) / 2 / (P * math.log(P))
    return L


def log_first_occurrence(lnS, k):
    """ln x* solving lnS + ln x - k ln ln x = 0 (HL1 count S x / ln^k x = 1), ln x > k."""
    lo, hi = float(k), 1e7
    f = lambda u: lnS + u - k * math.log(u)
    for _ in range(200):
        mid = (lo + hi) / 2
        if f(mid) > 0:
            hi = mid
        else:
            lo = mid
    return hi


if __name__ == "__main__":
    from primelab import provenance_line
    print(provenance_line())
    for y in YS:
        t = time.time()
        A, s, B, k0 = regen(y)
        k = len(A)
        n0 = int(A.min())
        H = A - n0
        ok1, ok2 = is_admissible(A), is_admissible_py([int(a) for a in A])
        np.savetxt(f"tuple266_y{y}.txt", H, fmt="%d",
                   header=f"Exp 266: admissible {k}-tuple (offsets h_i); it lies in a window of "
                          f"y={y} consecutive integers; pi(y)={pi(y)}")
        lnS = log_singular_series(H)
        u = log_first_occurrence(lnS, k)
        print(f"y={y} pi(y)={pi(y)} k={k} excess={k - pi(y)} span={int(H.max())} "
              f"greedy={k0} B={B} s={s} admissible(numpy)={ok1} admissible(python)={ok2}")
        print(f"  log10 S = {lnS / math.log(10):.1f}   first occurrence (S x/ln^k x = 1): "
              f"log10 x* = {u / math.log(10):.1f}   [{time.time() - t:.0f}s]", flush=True)
