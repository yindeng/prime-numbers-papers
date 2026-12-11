"""Exp 306 theory (no data).  Writes theory306.txt.  Usage: python3 theory306.py
Two-dial law (exp 124/294): E[w^O(n) z^O(n+h)] = S_{w,z}(h)(1 + c/L) m(w) m(z) on a window centred at y, L = log y,
m = Selberg-Delange mean density (lib sdelange, 4 terms).  Since m(-1) = 0 (1/Gamma(-1) = 0):
  zeroth order  E[1_{O(n)=k} lambda(n+h)]            = 0 at every order in 1/log y                      (no main term)
  first order   T_k(h) = E[1_{O(n)=k} lambda(n+h) O(n+h)] = -m'(-1) [w^k] { m(w) S_{w,-1}(h)(1 + c/L) }   (derivative principle)
  (d/dz z^O at z = -1 is -O lambda).  [w^k] by a Cauchy sum on |w| = 1 (N = 24 points).
Contrast (slope without memory): T_k^0 = p_k T_all, p_k = [w^k] m(w), T_all = -m'(-1).
(C) zeros of P_x(z) = sum_k N_k(x) z^k: in |z| <= 1.5 only two, real, near -1/N_1 and near -1 + L(x)/sum lambda Omega (Newton step;
    formula only, evaluated in grading from the data)."""
import os, sys, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sdelange import lambdas, density
from primelab.zomega import corrected
import mpmath as mp
YS = {'W5': 2e12 + 5e8, 'W6': 2e14 + 5e8}
LAGS = [1, 2, 3, 6]; KS = range(1, 7); NC = 24
ws = [cmath.exp(2j * math.pi * j / NC) for j in range(NC)]
lam = [lambdas(w) for w in ws]
d = 1e-4; lp, lm = lambdas(-1 + d), lambdas(-1 - d)
out = [provenance_line()]
for yn, y in YS.items():
    L = math.log(y)
    mprime = complex((density(lp, mp.mpf(-1 + d), y) - density(lm, mp.mpf(-1 - d), y)) / (2 * d)).real
    mw = [complex(density(l, mp.mpmathify(w), y)) for l, w in zip(lam, ws)]
    pk = {k: sum(m * w ** (-k) for m, w in zip(mw, ws)).real / NC for k in KS}
    Tall = -mprime
    out.append(f"ALL win={yn} y={y:.4e} m'(-1)={mprime:+.6e} T_all={Tall:+.6e} " + ' '.join(f"p{k}={pk[k]:.6f}" for k in KS))
    for h in LAGS:
        f = [m * corrected(w, -1, h, L) for m, w in zip(mw, ws)]
        for k in KS:
            Tk = -mprime * (sum(fv * w ** (-k) for fv, w in zip(f, ws)) / NC)
            out.append(f"SLOPE win={yn} h={h} k={k} T={Tk.real:+.6e} (imag {Tk.imag:+.1e}) T0={pk[k] * Tall:+.6e} ratio={Tk.real / (pk[k] * Tall):.4f}")
open('theory306.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
