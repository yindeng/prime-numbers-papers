"""Exp 273: W_q by sampling (P, n) residue classes with the exact joint rule of wterm273x.py
(special primes {2,3} U primes(q) by the general rule, other odd primes by the numerator rule).
Usage: python3 wterm273s.py QMIN QMAX KMAX PMAX(0=all) SAMPLES -> lines with W_q +- se"""
import math, random, sys
from math import gcd
sys.argv = [sys.argv[0], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[1], sys.argv[5]]
QMAX, KMAX, PMAX, QMIN, SAMP = (int(x) for x in sys.argv[1:6])
src = open('wterm273x.py').read()
head = src[src.index('A = (math.pi'):src.index('tot = 0.0')]
exec(head)
random.seed(2731)
for q in range(QMIN, QMAX + 1):
    Q = 2 * q ** 3; SP = specials(q); MS = 1
    for p in SP: MS *= p
    MOD = Q * MS
    nwin = 1 if q == 2 else sum(1 for j in range(1, q + 1) if gcd(j, q) == 1)
    vals = []
    while len(vals) < SAMP:
        P = random.randrange(MOD)
        if gcd(P, q) != 1: continue
        nn = random.randrange(2 * q * MS)
        N = P * (3 * q * q * nn - P * P); R = N % Q; RS = N % MOD; f = R / Q; s_ = 0.0
        for k in range(KMAX):
            L = math.sqrt(k + 1 - f) - math.sqrt(max(k - f, 0.0))
            w = odd_prod(Q * k - R, q); V = RS // Q + k
            for p in SP:
                if PMAX and p > PMAX: continue
                w *= (1 / (1 - 1 / p)) if V % p else 0.0
            s_ += L * (w - 1)
        vals.append(s_)
    c = nwin * 2 * math.sqrt(8 / 3)
    mean = sum(vals) / len(vals); sd = (sum((x - mean) ** 2 for x in vals) / (len(vals) - 1)) ** .5
    print(f"q={q:2d} windows {nwin:2d}  W_q = {c*mean:+.5f} +- {c*sd/len(vals)**.5:.5f}", flush=True)
