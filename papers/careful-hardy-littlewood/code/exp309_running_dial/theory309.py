"""Exp 309 theory (no lambda).  Writes theory309.txt.  f(p) = -e^{i eps_p}, c = 0.5, y0 = 1000.
F(s) = sum f(n) n^-s = [zeta(2s)/zeta(s)] R(s),  R(s) = prod_p (1 + p^-s)/(1 + e^{i eps_p} p^-s);  zeta(2s)/zeta(s) = zeta(2) w + ..., w = s - 1.
A: eps_p = c/log p.   log R(s) = const - i c sum_p p^-s/log p + ...,  sum_p p^-s/log p = C + w log w + O(w)
   => F ~ zeta(2) R_A(1) (-i c) w^2 log w,   w^2 log w <-> -2 x/log^3 x   =>  S_A/x ~ 2 i c zeta(2) R_A(1) / log^3 x.
B: eps_p = c/sqrt(log p).  sum_p p^-s (log p)^{-1/2} = C - 2 sqrt(pi) w^{1/2} + ...,  sum_p p^-s/log p = C' + w log w
   => F ~ zeta(2) R_B(1) [ 2 sqrt(pi) i c w^{3/2} + (c^2/2) w^2 log w ],  w^a <-> x (log x)^{-a-1}/Gamma(-a)
   => S_B/x ~ zeta(2) R_B(1) [ (3/2) i c (log x)^{-5/2} - c^2 (log x)^{-3} ].
R(1) = exp( sum_{p <= 1e9} log-terms (rconst309_out.txt) + tail ),  tail = int_{log P}^inf (1 - e^{i eps(t)})/t dt  (PNT density).
C: rotate only p <= y0:  R(s) entire near s = 1  =>  no main term at any order.
D: rotate only p > y0:  F = Z_z(s) prod_{p<=y0} (1 - z p^-s)/(1 + p^-s),  z = -e^{ic}  =>  Selberg-Delange, 4 terms (lib sdelange.G).
E: constant eps = c:  Selberg-Delange, 4 terms (lib sdelange.lambdas)."""
import os, sys, math, cmath, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sdelange import G, lambdas
import mpmath as mp
mp.mp.dps = 30
c = 0.5; Y0 = 1000; P = 1e9; Z2 = math.pi ** 2 / 6
LR = {}
for l in open('rconst309_out.txt'):
    m = re.match(r'LOGR (\w) (\S+) (\S+)', l)
    if m: LR[m[1]] = complex(float(m[2]), float(m[3]))
epsA = lambda t: c / t; epsB = lambda t: c / mp.sqrt(t)
tail = {k: complex(mp.quad(lambda t: (1 - mp.exp(1j * e(t))) / t, [mp.log(P), mp.inf])) for k, e in (('A', epsA), ('B', epsB))}
RA = cmath.exp(LR['A'] + tail['A']); RB = cmath.exp(LR['B'] + tail['B'])
z = -cmath.exp(1j * c); zm = mp.mpc(z.real, z.imag)
primes = [p for p in range(2, Y0 + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
def Pfac(s): return mp.fprod([(1 - zm * mp.power(p, -s)) / (1 + mp.power(p, -s)) for p in primes])
cD = mp.taylor(lambda s: G(s, zm) * Pfac(s), 1, 3, singular=True); lamD = [cD[k] * mp.rgamma(zm - k) for k in range(4)]
lamE = lambdas(zm)
def SD(lam, x):
    L = mp.log(x); return complex(mp.fsum(l * L ** (zm - 1 - k) for k, l in enumerate(lam)))
out = [provenance_line(), f"# c={c} y0={Y0}  R_A={RA:.6f} (tail {tail['A']:.5f})  R_B={RB:.6f} (tail {tail['B']:.5f})  z={z:.6f}"]
for X in (10 ** 8, 10 ** 9, 10 ** 10, 10 ** 11):
    L = math.log(X)
    A = 2j * c * Z2 * RA / L ** 3
    B = Z2 * RB * (1.5j * c * L ** -2.5 - c * c * L ** -3)
    D = SD(lamD, X); E = SD(lamE, X)
    for name, v in (('A', A), ('B', B), ('D', D), ('E', E)):
        out.append(f"PRED sched={name} X={X} mean_re={v.real:+.6e} mean_im={v.imag:+.6e} abs={abs(v):.6e} arg={cmath.phase(v):+.4f}")
open('theory309.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
