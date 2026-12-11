"""Exp 294 theory (no data).  Writes theory294.txt.  Usage: python3 theory294.py
For each window centre y and lag h:
  covariance law: Cov(Omega(n), Omega(n+h)) = K(h) + D(h)/L,  K = d_z d_w log S_{z,w}(h) at (1,1) (exp 124's singular series),
                  D = d_z d_w c_h(z, w) at (1,1) (exp 124's size shift), L = log y;
  memory at a dial z (w = conj z):  M_h(z) = E[z^O(n) w^O(n+h)] - E[z^O] E[w^O]  =  (S (1 + c/L) - 1) m(z) m(w),
                  m(z) = Selberg-Delange mean density of z^Omega at y (exp 133, 4 terms).
Kubilius product model without 1/Gamma (contrast): m_K(z) = prod_{p<=y} E_p[z^v] (1-1/p)^{-1}... taken as G(z) (e^gamma L)^(z-1)."""
import os, sys, math, cmath
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zomega import singular, c_corr, corrected
from primelab.sdelange import lambdas, density
import mpmath as mp
Ys = {'1e11': 1e11 + 5e8, '1e13': 1e13 + 5e8}
LAGS = list(range(1, 61)) + [105, 120, 165, 195, 199]
DIALS = {'q2': -1, 'q3': cmath.exp(2j * math.pi / 3), 'q4': 1j, 'q6': cmath.exp(2j * math.pi / 6)}
e = 1e-3
def mixed(f):
    return (f(1 + e, 1 + e) - f(1 + e, 1 - e) - f(1 - e, 1 + e) + f(1 - e, 1 - e)) / (4 * e * e)
out = [provenance_line()]
for h in LAGS:
    K = mixed(lambda z, w: math.log(abs(singular(z, w, h, P=10 ** 5))))
    D = mixed(lambda z, w: c_corr(z, w, h, P=10 ** 5).real)
    out.append(f"COV h={h} K={K:.6f} D={D:.5f}")
lam = {k: lambdas(z) for k, z in DIALS.items()}
for k, z in DIALS.items():
    w = z.conjugate()
    G = complex(lam[k][0] * mp.gamma(z)) if k != 'q2' else complex(mp.zeta(2))   # lambda_0 = G/Gamma(z); at z = -1 Gamma has a pole
    for yn, y in Ys.items():
        L = math.log(y)
        mz = complex(density(lam[k], z, y)); mw = mz.conjugate()
        mK = G * (math.exp(0.5772156649) * L) ** (z - 1)
        for h in (1, 2, 3, 4, 6, 12, 30):
            S = singular(z, w, h, P=10 ** 5); Sc = corrected(z, w, h, L)   # S (1 + c/L), analytic where a local factor vanishes
            M = (Sc - 1) * mz * mw
            out.append(f"MEM dial={k} y={yn} h={h} S={S.real:+.6f}{S.imag:+.6f}j Scorr={Sc.real:+.6f}{Sc.imag:+.6f}j m={mz.real:+.4e}{mz.imag:+.4e}j "
                       f"M={M.real:+.4e}{M.imag:+.4e}j |M|={abs(M):.3e} mKubilius={mK.real:+.3e}{mK.imag:+.3e}j")
open('theory294.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(l for l in out if 'h=1 ' in l or l.startswith('#')))
