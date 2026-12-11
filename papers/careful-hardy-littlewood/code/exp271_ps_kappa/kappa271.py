"""Exp 271: the constant kappa in the deficit law for primes in floor(n^{3/2}).

Write n = m^2 + t (m = round(sqrt n)). Then
  n^{3/2} = m^3 + (3/2) t m + (3/8) t^2/m + O(t^3/m^3),
so a_n = m^3 + (3/2) t m + r for a small r that depends on t^2/m.
Three classes:
  t even, any m : a = m^3 + 3im + r,          r = floor(3 t^2/(8m))
  t odd,  m even: a = m^3 + 3im + 3m/2 + r,   r = floor(3 t^2/(8m))
  t odd,  m odd : a = m^3 + 3im + (3m-1)/2 + s, s = floor(1/2 + 3 t^2/(8m))
For a prime p | m, a = r (resp. r, and -1/2 + s) mod p, a fixed residue.
For p not dividing m and p != 3, a mod p is uniform as i varies (3m is a unit).
For p = 3, a mod 3 is fixed by (m, r); averaged over m its factor is 1.
For p = 2 in the odd-t classes, the factor averages to 1.
Averaging prod_p [p does not divide a]/(1 - 1/p) over m, by CRT independently in p:
  e_p(v) = 1 + 1/(p(p-1)) if p does not divide v, else 1 - 1/p,
so the class means are
  E_even(r)  = A/(7/6)      * prod_{p | r, p != 3}    g(p)
  E_oe(r)    = A/(3/2*7/6)  * prod_{p | r, p >= 5}    g(p)
  E_oo(s)    = A/(3/2*7/6)  * prod_{p | 2s-1, p >= 5} g(p)
with A = zeta(2)zeta(3)/zeta(6) and g(p) = (p-1)^2/(p^2-p+1).
Each has mean 1 over its argument, so the excess sums converge.
The t-range on which r = k has length sqrt(8m/3)(sqrt(k+1) - sqrt k) for each
parity class (s: sqrt(s+1/2) - sqrt(s-1/2), and sqrt(1/2) at s = 0). Hence
  sum_t (E - 1) = kappa sqrt(m) + o(sqrt m), averaged over m,
  kappa = sqrt(8/3) [ S_even + S_oe/2 + S_oo/2 ],
and the prime count is the heuristic sum_n 1/ln a_n plus
  kappa sum_{m <= sqrt N} sqrt(m)/ln(m^3)  ~  (4/9) kappa N^{3/4} / ln N.
Usage: python3 kappa271.py [R]  -> kappa271_out.txt
"""
import sys, math
import numpy as np

R = int(sys.argv[1]) if len(sys.argv) > 1 else 4_000_000
A = (math.pi ** 2 / 6) * 1.2020569031595942853997 / (math.pi ** 6 / 945)
L = 2 * R + 2
spf = np.zeros(L, dtype=np.int64)
for i in range(2, int(L ** .5) + 1):
    if spf[i] == 0:
        blk = spf[i * i::i]
        blk[blk == 0] = i
spf[spf == 0] = np.arange(L)[spf == 0]


def prodg(v, skip):
    out = 1.0
    while v > 1:
        p = int(spf[v])
        while v % p == 0:
            v //= p
        if p not in skip:
            out *= (p - 1) ** 2 / (p * p - p + 1)
    return out


Ee, Eo = A / (7 / 6), A / (1.5 * 7 / 6)
S_even = S_oe = -1.0                       # r = 0: E = 0, weight sqrt(1) - sqrt(0) = 1
S_oo = (Eo - 1) * math.sqrt(0.5)          # s = 0: 2s - 1 = -1 has no prime factors
print(f"A = zeta(2)zeta(3)/zeta(6) = {A:.10f}")
for r in range(1, R):
    w = math.sqrt(r + 1) - math.sqrt(r)
    S_even += (Ee * prodg(r, {3}) - 1) * w
    S_oe += (Eo * prodg(r, {2, 3}) - 1) * w
    S_oo += (Eo * prodg(2 * r - 1, {2, 3}) - 1) * (math.sqrt(r + .5) - math.sqrt(r - .5))
    if r + 1 in (10 ** 4, 10 ** 5, 10 ** 6, R):
        k = math.sqrt(8 / 3) * (S_even + S_oe / 2 + S_oo / 2)
        print(f"R = {r+1:>8}: S_even = {S_even:+.5f}  S_oe = {S_oe:+.5f}  S_oo = {S_oo:+.5f}  kappa = {k:+.5f}", flush=True)
