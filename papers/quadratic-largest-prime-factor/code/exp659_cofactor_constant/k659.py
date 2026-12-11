"""Exp 659: closed form for exp 658's cofactor constant K.
Weights w(m) = A g(m)/m, g multiplicative: g(2) = 2, g(2^e) = 0 (e >= 2); g(q^e) = 2 c_q, c_q = (1-1/q)/(1-2/q)
(q = 1 mod 4); g(q^e) = 0 (q = 3 mod 4).  E(s) = sum g(m) m^{-1-s} = zeta(1+s) L(1+s, chi_-4) H(s), with x = q^{-1-s}:
  h_2 = (1+2x)(1-x),  h_q = (1-x)(1 + x q/(q-2)) (q = 1 mod 4),  h_q = 1 - x^2 (q = 3 mod 4).
Then sum_{m<=M} g(m)/m = R ln M + C0 + o(1), R = L(1) H(0), C0 = R (gamma + L'/L(1, chi_-4) + H'(0)/H(0)), so
  A = 1/(L(1) H(0))   (must equal the n^2+1 Bateman-Horn constant 1.3728134628...)
  K = C0/R = gamma + L'/L(1, chi_-4) + H'(0)/H(0),  L'/L(1, chi_-4) = gamma + 2 ln 2 + 3 ln pi - 4 ln Gamma(1/4).
Usage: k659.py PMAX  (Euler product over primes < PMAX; tail of H'/H is about -sum_{q > PMAX} chi(q)-weighted ln q/q^2,
  bounded by sum_{q > P} 2 ln q/q^2 ~ 2/P)."""
import sys, math
import mpmath as mp
import numpy as np
mp.mp.dps = 30
P = int(sys.argv[1])
s = np.ones(P, bool); s[:2] = False
for i in range(2, int(P**.5) + 1):
    if s[i]: s[i*i::i] = False
q = np.nonzero(s)[0].astype(np.float64); x = 1 / q; lq = np.log(q)
r1 = (q % 4 == 1); r3 = (q % 4 == 3); r2 = (q == 2)
lnh = np.zeros_like(q); d = np.zeros_like(q)
lnh[r2] = np.log((1 + 2*x[r2]) * (1 - x[r2])); d[r2] = (2/(1 + 2*x[r2]) - 1/(1 - x[r2])) * (-x[r2]*lq[r2])
a = q[r1] / (q[r1] - 2)
lnh[r1] = np.log((1 - x[r1]) * (1 + a*x[r1])); d[r1] = (-1/(1 - x[r1]) + a/(1 + a*x[r1])) * (-x[r1]*lq[r1])
lnh[r3] = np.log(1 - x[r3]**2); d[r3] = (2*x[r3]**2/(1 - x[r3]**2)) * lq[r3]
H0 = math.exp(math.fsum(lnh)); dH = math.fsum(d)
LL = mp.euler + 2*mp.log(2) + 3*mp.log(mp.pi) - 4*mp.log(mp.gamma(mp.mpf(1)/4))
A = 1 / (float(mp.pi/4) * H0)
K = float(mp.euler + LL) + dH
print(f"Euler product over primes < {P}: H(0) = {H0:.12f}, H'(0)/H(0) = {dH:.10f} (tail bound ~ {2/P:.1e})")
print(f"L'/L(1, chi_-4) = gamma + 2 ln 2 + 3 ln pi - 4 ln Gamma(1/4) = {float(LL):.12f}")
print(f"A = 1/(L(1) H(0)) = {A:.10f}   (n^2+1 Bateman-Horn constant 1.3728134628)")
print(f"K = 2 gamma + 2 ln 2 + 3 ln pi - 4 ln Gamma(1/4) + H'(0)/H(0) = {K:.8f}")
