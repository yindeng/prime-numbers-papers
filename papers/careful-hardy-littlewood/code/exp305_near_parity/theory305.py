"""Exp 305 theory (no data).  Writes theory305.txt.  Usage: python3 theory305.py
Dials z = -exp(i eps) near -1.
(A) prefix sums  SD(eps, x) = sum_{n<=x} z^Omega(n)  ~  x sum_k lambda_k (log x)^(z-1-k)   (Selberg-Delange, 4 terms, lib sdelange);
    sum_{n<=x} lambda(n) Omega(n) = (1/i) d/d eps SD at eps = 0  (central difference, step 1e-4);
    crossover eps*(x) = 0.7 sqrt(x) / |d SD / d eps|  (where the bias equals a typical Liouville fluctuation 0.7 sqrt x).
(B) memory on windows centred at y:  M_h(z) = (S_{z,zbar}(h)(1 + c/L) - 1) |m(z)|^2,  m = Selberg-Delange density (exp 294's law)."""
import os, sys, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sdelange import lambdas, density
from primelab.zomega import corrected
import mpmath as mp
XS = [10 ** 8, 10 ** 9, 10 ** 10, 10 ** 11]
EPS_A = [1e-4, 3e-4, 1e-3, 3e-3, 0.01, 0.03, 0.1, 0.3, 1.0]
EPS_B = [0.1, 0.25, 0.5, 0.75, 1.0, 1.25, math.pi / 2]
YS = {'W3': 1e12 + 5e8, 'W4': 1e14 + 5e8}
LAGS = [1, 2, 3, 6]
dial = lambda e: -cmath.exp(1j * e)
cache = {}
def lam(e):
    if e not in cache: cache[e] = lambdas(dial(e))
    return cache[e]
def SD(e, x):
    z = mp.mpmathify(dial(e)); L = mp.log(x)
    return complex(x * mp.fsum(l * L ** (z - 1 - k) for k, l in enumerate(lam(e))))
out = [provenance_line()]
h = 1e-4
for x in XS:
    d = (SD(h, x) - SD(-h, x)) / (2 * h)            # d SD / d eps at 0
    lo = d / 1j
    out.append(f"LOM x={x} sum_lambda_Omega_pred={lo.real:+.6e} (imag {lo.imag:+.1e}) zeta2_x_over_log2={float(mp.zeta(2)) * x / math.log(x) ** 2:.6e} "
               f"eps_star={0.7 * math.sqrt(x) / abs(d):.3e}")
    for e in EPS_A:
        s = SD(e, x); out.append(f"SD x={x} eps={e:g} re={s.real:+.6e} im={s.imag:+.6e} abs={abs(s):.6e}")
for e in EPS_B:
    z = dial(e); w = z.conjugate()
    for yn, y in YS.items():
        L = math.log(y); m = complex(density(lam(e), mp.mpmathify(z), y))
        for hh in LAGS:
            Sc = corrected(z, w, hh, L); M = (Sc - 1) * abs(m) ** 2
            out.append(f"MEM eps={e:.6f} win={yn} h={hh} m={m.real:+.6e}{m.imag:+.6e}j Scorr={Sc.real:+.6f}{Sc.imag:+.6f}j M={M.real:+.6e}{M.imag:+.6e}j")
open('theory305.txt', 'w').write('\n'.join(out) + '\n')
print('\n'.join(l for l in out if not l.startswith('SD ')))
