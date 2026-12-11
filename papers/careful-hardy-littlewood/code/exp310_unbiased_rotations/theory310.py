"""Exp 310 theory (no lambda).  Writes theory310.txt.
S: f(p) = -e^{+-i} (balanced by frac(p sqrt3) < 1/2), z = -cos 1:  mean ~ H_S(1) (log x)^{z-1} / Gamma(z)  (Selberg-Delange, leading order).
E: f(p) = -e^{i} constant:  Selberg-Delange, 4 terms (lib sdelange).
T: f(n) = lambda(n) n^{i}  and  Q: f(p) = -e^{2 pi i frac(p sqrt2)} (average 0):  no main term (T: partial summation from L(x); Q: z_eff = 0, 1/Gamma(0) = 0)."""
import os, sys, math, cmath, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sdelange import lambdas
import mpmath as mp
H = None
for l in open('hconst310_out.txt'):
    if l.startswith('HS '): _, a, b = l.split(); H = complex(float(a), float(b))
zS = -math.cos(1.0); zE = -cmath.exp(1j); lamE = lambdas(mp.mpc(zE.real, zE.imag))
out = [provenance_line(), f"# H_S = {H}, z_S = {zS:.6f}, z_E = {zE}"]
for X in (10 ** 8, 10 ** 9, 10 ** 10, 10 ** 11):
    L = math.log(X); S = H * L ** (zS - 1) / math.gamma(zS)
    E = complex(mp.fsum(l * mp.log(X) ** (mp.mpc(zE.real, zE.imag) - 1 - k) for k, l in enumerate(lamE)))
    out.append(f"PRED sched=S X={X} mean_re={S.real:+.6e} mean_im={S.imag:+.6e} abs={abs(S):.6e}")
    out.append(f"PRED sched=E X={X} mean_re={E.real:+.6e} mean_im={E.imag:+.6e} abs={abs(E):.6e}")
open('theory310.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
