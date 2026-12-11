"""SUPERSEDED by wterm273x.py: this first version omits p = 2, whose parity coupling to R is the main term (see note).
Exp 273: analytic window terms for the prime-deficit constant of floor(n^{3/2}).

Near x0 = P/q (P = qm + j, gcd(j, q) = 1), write U = q^2 n - P^2, N = P(3 q^2 n - P^2)
(an integer), and eps = (n^{3/2} - N/(2q^3)) >= 0, which is about 3u^2/(8 x0) with u = n - x0^2.
Then a_n = floor(N/(2q^3) + eps) = (N - R)/(2q^3) + k with R = N mod 2q^3 and
k = floor(R/(2q^3) + eps). For a prime p | P with p not dividing 2q:
  2q^3 a_n = 2q^3 k - R (mod p),
so p | a_n iff p | v, v = 2q^3 k - R. Averaging over P (p | P with probability 1/p) gives
the same local factor as at the stretch centre,
  E_q(v) = prod_{p not dividing 2q} e_p(v),  e_p(v) = 1 + 1/(p(p-1)) if p does not divide v, else 1 - 1/p,
and the window term (per stretch, units of sqrt m) is
  W_q = phi(q) * 2 sqrt(8/3) * < sum_{k>=0} L_k(rho) (E_q(2q^3 k - R) - 1) >_{P, n mod 2q},
  L_k(rho) = sqrt(k+1-rho) - sqrt(max(k-rho, 0)),  rho = R/(2q^3).
phi(q) windows per stretch (x0 = m + j/q, j/q in (-1/2, 1/2]; for q = 2 one shared end per stretch).
Usage: python3 wterm273.py [KMAX] -> wterm273_out.txt"""
import math, sys
from math import gcd
KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
A = (math.pi ** 2 / 6) * 1.2020569031595942853997 / (math.pi ** 6 / 945)
LIM = 2 * 6 ** 3 * (KMAX + 2)
spf = list(range(LIM + 1))
for i in range(2, int(LIM ** .5) + 1):
    if spf[i] == i:
        for j in range(i * i, LIM + 1, i):
            if spf[j] == j:
                spf[j] = i


def E(v, q):
    pre = A
    for p in {p for p in (2, 3, 5) if (2 * q) % p == 0}:
        pre /= 1 + 1 / (p * (p - 1))
    v = abs(v)
    if v == 0:
        return 0.0
    out = pre
    while v > 1:
        p = spf[v]
        while v % p == 0:
            v //= p
        if (2 * q) % p:
            out *= (p - 1) ** 2 / (p * p - p + 1)
    return out


def phi(q):
    return sum(1 for j in range(1, q + 1) if gcd(j, q) == 1)


for q in (2, 3, 4, 5, 6):
    Q = 2 * q ** 3
    cases = [(P, nn) for P in range(Q) if gcd(P, q) == 1 for nn in range(2 * q)]
    acc = 0.0
    for P, nn in cases:
        R = (P * (3 * q * q * nn - P * P)) % Q
        rho = R / Q
        s = 0.0
        for k in range(KMAX):
            L = math.sqrt(k + 1 - rho) - math.sqrt(max(k - rho, 0.0))
            s += L * (E(Q * k - R, q) - 1)
        acc += s
    nwin = 1 if q == 2 else phi(q)
    Wq = nwin * 2 * math.sqrt(8 / 3) * acc / len(cases)
    print(f"q={q}: windows/stretch {nwin}, W_q = {Wq:+.4f}  (units of sqrt m)", flush=True)
