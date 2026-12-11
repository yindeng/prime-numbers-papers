"""Two primes in one linear equation, a*m + s*b*n = N (s = +1 sum, -1 difference, gcd(a, b) = 1).

Moved from exp140 (unchanged logic): `singular`, `odd_prime_factors`, `C2` from `ss140.py`; `build`, `lam_of`,
`R`, `ref` from `count140.py`; `D` from `post140.py`.

R(N) = sum Lambda(m) Lambda(n) over m, n >= 1 with a*m + s*b*n = N and n <= N/b (exp 140's convention).
`build(M)` must be called first; it fills module globals that forked worker processes share.
"""
import math
import numpy as np
from .sieve import primes_upto

C2 = 0.66016181584686957392781211001455577843262336028473  # twin prime constant

def odd_prime_factors(n):
    n = abs(n); out = []
    while n % 2 == 0: n //= 2
    f = 3
    while f * f <= n:
        if n % f == 0:
            out.append(f)
            while n % f == 0: n //= f
        f += 2
    if n > 1: out.append(n)
    return out

def singular(a, b, N):
    """HL singular series: 2 C2 prod_{l | abN, l > 2} (l-1)/(l-2) if gcd(N, ab) = 1 and parity holds, else 0."""
    if math.gcd(N, a * b) != 1: return 0.0
    if (a * b) % 2 == 1 and N % 2 == 1: return 0.0
    s = 2 * C2
    for l in odd_prime_factors(a * b * N):
        s *= (l - 1) / (l - 2)
    return s

C = PP = PPLOG = NV = NW = None   # globals shared with forked workers

def build(M):
    """C[m] = 1 if m prime, 2 if m = p^k (k >= 2), else 0, for m <= M; arrays of all prime powers."""
    global C, PP, PPLOG, NV, NW
    P = primes_upto(M)
    C = np.zeros(M + 1, np.uint8); C[P] = 1
    pp, pl = [], []
    for p in P[:np.searchsorted(P, math.isqrt(M), 'right')]:
        q = int(p) * int(p)
        while q <= M: pp.append(q); pl.append(math.log(p)); q *= int(p)
    o = np.argsort(pp); PP = np.array(pp, np.int64)[o]; PPLOG = np.array(pl)[o]
    C[PP] = 2
    NV = np.concatenate([P, PP]); NW = np.concatenate([np.log(P.astype(float)), PPLOG])
    o = np.argsort(NV, kind='stable'); NV = NV[o]; NW = NW[o]
    del P

def lam_of(m):
    """Lambda(m) for an int64 array m (all <= M)."""
    c = C[m]; out = np.zeros(len(m))
    k = c == 1; out[k] = np.log(m[k].astype(float))
    k = c == 2
    if k.any(): out[k] = PPLOG[np.searchsorted(PP, m[k])]
    return out

def R(args):
    """args = (a, b, s, N); returns (a, b, s, N, R)."""
    a, b, s, N = args
    nmax = N // b if s < 0 else (N - a) // b          # n <= N/b, and m >= 1 for the sum
    j = np.searchsorted(NV, nmax, 'right'); tot = 0.0
    for i in range(0, j, 10**7):                      # blocks bound the memory per worker
        n, w = NV[i:min(j, i + 10**7)], NW[i:min(j, i + 10**7)]
        t = N - s * b * n
        if a > 1:
            k = t % a == 0; t, w = t[k], w[k]
        tot += float(np.dot(w, lam_of(t // a)))
    return a, b, s, N, tot

def ref(a, b, s, N):
    """Brute force R for tests."""
    def lam(k):
        if k < 2: return 0.0
        for p in range(2, k + 1):
            if k % p == 0:
                while k % p == 0: k //= p
                return math.log(p) if k == 1 else 0.0
    tot = 0.0
    for n in range(1, N // b + 1):
        t = N - s * b * n
        if t % a == 0 and t // a >= 1: tot += lam(t // a) * lam(n)
    return tot

def D(a, b, s, N, k=20001):
    """sum over lattice points of ln m ln n, by the midpoint rule in n (spacing a in n)."""
    nmax = N / b if s < 0 else (N - a) / b
    n = (np.arange(k) + 0.5) * nmax / k; m = (N - s * b * n) / a
    m = np.maximum(m, 1.0); n = np.maximum(n, 1.0)
    return float(np.mean(np.log(m) * np.log(n))) * nmax / a
