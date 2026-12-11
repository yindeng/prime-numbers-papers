"""Exp 745: constants A = prod_p P(v_p(f) = 0)/(1 - 1/p) for the cubics, via the Dedekind residue of the cubic field
(A = (1/Res) prod_p [P(v_p = 0)/(1 - 1/p) * zeta_{K,p}(1)/zeta_p(1)], absolutely convergent). Also re-derives the
quadratic constants of lib wdickman (n^2+1, n^2+n+1) as a check. python3 const745.py [PMAX]"""
import sys, math
from mpmath import mp, mpf, psi, exp, pi, cbrt, log, sqrt
mp.dps = 20
PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 10**7
sv = bytearray([1]) * (PMAX + 1); sv[0] = sv[1] = 0
for i in range(2, int(PMAX**0.5) + 1):
    if sv[i]: sv[i*i::i] = bytearray(len(sv[i*i::i]))
primes = [i for i in range(2, PMAX + 1) if sv[i]]
def roots_brute(f, p): return sum(1 for n in range(p) if f(n) % p == 0)
# per polynomial: (P(v_p = 0) for ramified/special p, root count r_p for others, local zeta_K factor type)
def cub2(p):   # n^3 + 2: ramified 2 (v=1 w.p. 1/2), 3 (v=1 w.p. 1/3)
    if p == 2: return 0.5, 1.0
    if p == 3: return 2/3, 1.0
    r = 1 if p % 3 == 2 else (3 if pow(2, (p - 1)//3, p) == 1 else 0)
    return 1 - r/p, {3: (1 - 1/p)**-2, 1: 1/(1 - 1/p**2), 0: (1 - 1/p)/(1 - 1/p**3)}[r]
def cyc(p):    # n^3 - 3n + 1: ramified 3 (v=1 w.p. 1/3); r = 3 iff p = +-1 mod 9
    if p == 3: return 2/3, 1.0
    r = 3 if p % 9 in (1, 8) else 0
    return 1 - r/p, {3: (1 - 1/p)**-2, 0: (1 - 1/p)/(1 - 1/p**3)}[r]
def q1(p):     # n^2 + 1
    if p == 2: return 0.5, 1.0
    r = 2 if p % 4 == 1 else 0
    return 1 - r/p, {2: 1/(1 - 1/p), 0: 1/(1 + 1/p)}[r]
def q3(p):     # n^2 + n + 1
    if p == 3: return 2/3, 1.0
    r = 2 if p % 3 == 1 else 0
    return 1 - r/p, {2: 1/(1 - 1/p), 0: 1/(1 + 1/p)}[r]
for f, fn in ((lambda n: n**3 + 2, cub2), (lambda n: n**3 - 3*n + 1, cyc)):   # check root counts
    for p in primes[:200]:
        P0, _ = fn(p)
        if p > 3: assert abs(P0 - (1 - roots_brute(f, p)/p)) < 1e-12, p
def chi9(a, w):  # cubic character mod 9, generator 2
    k = [1, 2, 4, 8, 7, 5].index(a % 9); return w**k
w = exp(2j * pi / 3)
L9 = -sum(chi9(a, w) * psi(0, mpf(a)/9) for a in (1, 2, 4, 5, 7, 8)) / 9
eps = 1 + cbrt(2) + cbrt(4)
res = {'n^3+2': 2*pi*log(eps)/sqrt(108), 'n^3-3n+1': abs(L9)**2, 'n^2+1': pi/4, 'n^2+n+1': pi/sqrt(27)}
fns = {'n^3+2': cub2, 'n^3-3n+1': cyc, 'n^2+1': q1, 'n^2+n+1': q3}
for name, fn in fns.items():
    prod, raw = 1.0, 1.0
    for p in primes:
        P0, Lp = fn(p); prod *= P0/(1 - 1/p)*Lp; raw *= P0/(1 - 1/p)
    print(f"{name}: Res {float(res[name]):.10f}  A = {float(prod/res[name]):.10f}  (raw product to {PMAX}: {raw:.6f})")
