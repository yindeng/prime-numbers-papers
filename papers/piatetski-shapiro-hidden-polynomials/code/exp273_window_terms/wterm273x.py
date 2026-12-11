"""Exp 273: exact window terms W_q (no sampling).

Window around x0 = P/q, P = q m + j, gcd(j, q) = 1. With N = P(3 q^2 n - P^2), R = N mod 2q^3,
R2 = N mod 4q^3 and k = floor(R/(2q^3) + eps) (eps ~ 3u^2/(8 x0)), a_n = (N - R)/(2q^3) + k exactly, and
  odd p | P, p not dividing q : p | a_n  iff  p | v,  v = 2q^3 k - R;
  special p in {2, 3} U primes(q) (review fix): a_n = floor((N mod 2q^3 S)/(2q^3)) + k (mod p) for every P, S = prod of specials, treated jointly.
Averaging over P (each odd p | P with probability 1/p, independently of P mod 4q^3 by CRT):
  E[weight] = l2 * prod_{odd p not dividing q} e_p(v),  e_p(v) = 1 + 1/(p(p-1)) if p does not divide v, else 1 - 1/p,
  l2 = 2 [V2 odd] if 2 | P (q odd), else 1.
The odd product is C_q * prod_{odd p | v, p not dividing q} g(p), C_q = A / ((1+1/2) prod_{p | q, odd}(1 + 1/(p(p-1)))),
A = zeta(2)zeta(3)/zeta(6), g(p) = (p-1)^2/(p^2-p+1); with a cutoff PMAX the products run over p <= PMAX.
Band measure: 2 sqrt(8/3)(sqrt(k+1-f) - sqrt(max(k-f, 0))), f = frac(R/2q^3), per sqrt(m); n_win(q) = phi(q)
(1 for q = 2, the shared stretch end). Average over P mod 4q^3 (gcd(P, q) = 1) and n mod 4q.
Usage: python3 wterm273x.py QMAX KMAX PMAX(0 = all primes) -> table"""
import math, sys
from math import gcd
QMAX, KMAX, PMAX = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
A = (math.pi ** 2 / 6) * 1.2020569031595942853997 / (math.pi ** 6 / 945)
LIM = max(2 * QMAX ** 3 * (KMAX + 2), PMAX + 1)
spf = bytearray(0)  # use a list of smallest prime factors
spf = list(range(LIM + 1))
for i in range(2, int(LIM ** .5) + 1):
    if spf[i] == i:
        for j in range(i * i, LIM + 1, i):
            if spf[j] == j:
                spf[j] = i
PRIMES = [p for p in range(3, (PMAX or 10 ** 6) + 1, 2) if spf[p] == p] if PMAX else None


def specials(q):
    S = {2, 3}
    x = q
    for d in range(2, q + 1):
        while x % d == 0:
            S.add(d); x //= d
    return sorted(S)


def odd_prod(v, q):
    """Numerator rule for primes outside specials(q) (review fix: 3 and primes of q handled jointly by
    the general rule below)."""
    v = abs(v)
    if v == 0:
        return 0.0
    SP = specials(q)
    if PMAX:
        out = 1.0
        for p in PRIMES:
            if p in SP:
                continue
            out *= (1 - 1 / p) if v % p == 0 else (1 + 1 / (p * (p - 1)))
        return out
    C = A
    for p in SP:
        C /= 1 + 1 / (p * (p - 1))
    out = C
    while v > 1:
        p = spf[v]
        while v % p == 0:
            v //= p
        if p not in SP:
            out *= (p - 1) ** 2 / (p * p - p + 1)
    return out


tot = 0.0
QMIN = int(sys.argv[4]) if len(sys.argv) > 4 else 2
for q in range(QMIN, QMAX + 1):
    Q = 2 * q ** 3
    SP = specials(q)
    MS = 1
    for p in SP:
        MS *= p
    MOD = Q * MS                       # N mod MOD gives a_n mod p for every special p (general rule)
    nwin = 1 if q == 2 else sum(1 for j in range(1, q + 1) if gcd(j, q) == 1)
    acc = 0.0; cnt = 0
    for P in range(MOD):
        if gcd(P, q) != 1:
            continue
        for nn in range(2 * q * MS):
            N = P * (3 * q * q * nn - P * P)
            R = N % Q; RS = N % MOD; f = R / Q
            s_ = 0.0
            for k in range(KMAX):
                L = math.sqrt(k + 1 - f) - math.sqrt(max(k - f, 0.0))
                w = odd_prod(Q * k - R, q)
                V = RS // Q + k            # a_n = V (mod p) for each special p
                for p in SP:
                    if PMAX and p > PMAX:
                        continue
                    w *= (1 / (1 - 1 / p)) if V % p else 0.0
                s_ += L * (w - 1)
            acc += s_; cnt += 1
    Wq = nwin * 2 * math.sqrt(8 / 3) * acc / cnt
    tot += Wq
    print(f"q={q:2d} windows {nwin:2d}  W_q = {Wq:+.5f}   cumulative {tot:+.5f}", flush=True)
