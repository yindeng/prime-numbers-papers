"""Exp 279: the zero rule on a grid.  For each b <= 30 and prime p <= 31 with p | k = b+1 and each h <= 6 with p not
dividing h, compute the p-part of mu_h, the mean over x mod p^e of e(a x^k / p^e), where p^e || D/gcd(A, D), A = p^b b^b,
D = h^b k^k, a = -A/g * (D/g/p^e)^{-1} mod p^e.  Directly by brute force when p^e <= 2e7 (independent of the reduction
used in the proof), otherwise by the reduction S(p^e) = p^{k-1} S(p^{e-k}) down to e <= k and brute force there.
Prediction (pred279.txt): the p-part is 0 iff gcd(k, p-1) = 1.  Usage: python3 grid279.py"""
import os, sys, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
import numpy as np

def vp(n, p):
    v = 0
    while n % p == 0: n //= p; v += 1
    return v

def brute(a, k, q):
    x = np.arange(q, dtype=object) if q > 10**6 else np.arange(q, dtype=np.int64)
    r = np.array([pow(int(t), k, q) * a % q for t in range(q)], dtype=np.float64) if q <= 10**6 else None
    if r is None:
        s = 0j
        for t in range(q): s += cmath.exp(2j * math.pi * (pow(t, k, q) * a % q) / q)
        return s / q
    return np.exp(2j * np.pi * r / q).mean()

def reduced(a, k, p, e):
    if e > k: return reduced(a, k, p, e - k) / p
    return brute(a, k, p ** e)

print(provenance_line())
primes = [p for p in range(2, 32) if all(p % d for d in range(2, p))]
bad = 0
for b in range(1, 31):
    k = b + 1
    for p in primes:
        if k % p: continue
        pred_zero = math.gcd(k, p - 1) == 1
        vals = []
        for h in range(1, 7):
            if h % p == 0: continue
            A, D = p ** b * b ** b, h ** b * k ** k
            g = math.gcd(A, D); A //= g; D //= g
            e = vp(D, p); q = p ** e
            a = (-A) * pow(D // q, -1, q) % q
            mu = brute(a, k, q) if q <= 2 * 10**7 else reduced(a, k, p, e)
            vals.append((h, e, abs(mu), 'brute' if q <= 2 * 10**7 else 'reduced'))
        zero = all(v[2] < 1e-9 for v in vals)
        ok = zero == pred_zero; bad += not ok
        print(f"b={b:2d} k={k:2d} p={p:2d} gcd(k,p-1)={math.gcd(k, p - 1)}  predicted {'zero' if pred_zero else 'nonzero'}  "
              f"max|mu_p|={max(v[2] for v in vals):.3e} min={min(v[2] for v in vals):.3e} e={vals[0][1]} ({vals[0][3]})  {'OK' if ok else 'MISMATCH'}")
print(f"mismatches: {bad}")
