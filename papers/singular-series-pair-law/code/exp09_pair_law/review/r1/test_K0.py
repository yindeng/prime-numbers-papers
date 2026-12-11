"""Independent numerical test of Lemma K0 (eq:K0r, eq:K0)."""
import sys, random, math, itertools
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import factor, omega, ramanujan_sf, ramanujan, S as S_slow, e
from fast import Prefix, S_direct, F_values
from math import gcd, log, sqrt

rng = random.Random(777)
ODDP = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]

def E(a, q):
    return 2 ** omega(q) * sqrt(q / gcd(a, q)) * (1 + log(q))

def sanity():
    # fast code against slow definition-level code
    for _ in range(40):
        q = math.prod(rng.sample(ODDP[:8], rng.randrange(1, 4)))
        a = rng.randrange(-q, 2 * q); A = rng.randrange(-3 * q, 3 * q); B = A + rng.randrange(0, 2 * q)
        s1 = S_slow(a, q, A, B); s2 = S_direct(a, q, A, B); s3 = Prefix(a, q).S(A, B)
        assert abs(s1 - s2) < 1e-6 and abs(s1 - s3) < 1e-6, (q, a, A, B, s1, s2, s3)
        assert abs(ramanujan(q, a) - ramanujan_sf(q, a)) < 1e-6
    print("sanity ok")

def exhaustive_r1(q, a):
    """sup over ALL intervals of |S - (N/q) c_q(a)| / E(a;q), r = 1.
    An integer set {A..A+M-1} (M>=0 points) is I∩Z for intervals of every real length N in [max(M-1,0), M+1]
    (N=M+1 only as a sup, N = M-1 attained by closed intervals).  The deviation is affine in N, so the sup
    is at the endpoints.  Periodicity: M -> M+q adds c_q(a) to S and q to N, so M in [0,q) suffices; A mod q."""
    pf = Prefix(a, q); c = ramanujan_sf(q, a); Ev = E(a, q)
    A = np.arange(q, dtype=np.int64)
    worst = 0.0
    Ms = range(0, q) if q <= 4000 else sorted(set(rng.randrange(q) for _ in range(1500)) | {0, 1, 2, q - 1, q // 2})
    for M in Ms:
        s = pf.upto(A + M) - pf.P[:q]
        for N in (max(M - 1, 0), M + 1):
            d = np.abs(s - N * c / q).max()
            worst = max(worst, d)
    return worst / Ev

def main():
    sanity()
    overall = (0, None)
    print("--- r = 1, exhaustive over all intervals (all starts mod q, all lengths; sampled lengths if q>4000) ---")
    for k in range(0, 6):
        worst_k = (0, None); nq = 0
        if k == 0: qs = [1]
        else:
            qs = set()
            for _ in range(400):
                ps = rng.sample(ODDP[: (10 if k >= 4 else (14 if k == 3 else 29))], k)
                q = math.prod(ps)
                if q <= (20000 if k < 5 else 300000): qs.add(q)
            qs = sorted(qs)[: (30 if k <= 3 else (12 if k == 4 else 4))]
            if k == 1: qs = ODDP[:12] + [211, 499, 997, 1999, 3989]
        for q in qs:
            nq += 1
            fs = factor(q)
            aset = {0, 1, 2, q - 1}
            for d in set(math.prod(c) for r_ in range(1, len(fs) + 1) for c in itertools.combinations(fs, r_)):
                aset.add(d); aset.add(d * rng.randrange(1, 50))
            aset |= {rng.randrange(1, 5 * q) for _ in range(3 if q > 3000 else 6)}
            for a in sorted(aset):
                r = exhaustive_r1(q, a)
                if r > worst_k[0]: worst_k = (r, (q, a, gcd(a, q)))
                assert r <= 1 + 1e-9, ("K0 FAILS", q, a, r)
        print("omega=%d: %d moduli, worst sup|S-(N/q)c_q(a)|/E = %.4f at (q,a,(a,q))=%s" % (k, nq, worst_k[0], worst_k[1]))
        if worst_k[0] > overall[0]: overall = worst_k
    print("K0 (r=1) overall worst ratio: %.4f at %s" % overall)

    # second line of (eq:K0): |S| <= N (a,q)/q + 2^omega (a,q)^{1/2} q^{1/2} (1+ln q): implied; check the weaker ratio too
    print("--- congruence variant n = s (mod r), random samples ---")
    worst = (0, None); n = 0
    for _ in range(6000):
        k = rng.randrange(1, 6)
        q = math.prod(rng.sample(ODDP[:12], k))
        if q > 2_000_000: continue
        r = rng.choice([1, 2, 3, 4, 5, 6, 7, 8, 16, 25, 64, 100, 1009])
        if gcd(r, q) != 1: continue
        a = rng.choice([0, 1, rng.randrange(1, 3 * q), rng.choice(factor(q)) * rng.randrange(1, 30), q])
        s = rng.randrange(-2 * r, 3 * r)
        lo = rng.uniform(-3 * q, 3 * q)
        N = rng.choice([0, rng.uniform(0, 3), rng.uniform(0, r), rng.uniform(0, sqrt(q) * r), rng.uniform(0, 2 * q * r) if q * r < 3e5 else rng.uniform(0, 3e5)])
        if rng.random() < .3: lo = float(round(lo)); N = float(round(N))
        hi = lo + N
        lc, hc = rng.random() < .5, rng.random() < .5
        A = math.ceil(lo) if lc else math.floor(lo) + 1
        B = math.floor(hi) if hc else math.ceil(hi) - 1
        # n in [A,B], n = s mod r
        n0 = A + ((s - A) % r)
        if n0 > B: val = 0j
        else:
            nn = np.arange(n0, B + 1, r, dtype=np.int64)
            val = F_values(a, q, nn).sum()
        dev = abs(val - N / (r * q) * ramanujan_sf(q, a))
        ratio = dev / E(a, q); n += 1
        if ratio > worst[0]: worst = (ratio, (q, a, r, s, lo, hi, lc, hc))
        assert ratio <= 1 + 1e-9, ("K0r FAILS", q, a, r, s, lo, hi, ratio)
    print("%d samples, worst ratio %.4f at (q,a,r,s,lo,hi,closedL,closedR)=%s" % (n, worst[0], worst[1]))

main()
