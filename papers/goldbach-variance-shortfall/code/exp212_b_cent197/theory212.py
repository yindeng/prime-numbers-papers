"""Exp 212: residue constants for the e-profile terms of B in exp 197's centring, by a general formula (written afresh; its
four-slot constant must reproduce exp 211's independently derived b_P4 = 0.85696 TOTAL, 0.24752 UP).
For a term with sign sigma, local (A_no, A_yes) at every odd prime and pole order c (A_yes / A_no = 1 + c/l + O(1/l^2)):
  CG = 16 prod_l A_yes (1 - 1/l)^c (1/2)^c,  dl = Ghat'(0)/Ghat(0) = c ln2 + sum_l ln l (c/(l-1) - (rho-1)/rho) + c gamma
  num / N^2 gets: c = 2: sigma CG [Z0 lam0 ln N + Z1 lam0 + Z0 lam1 + Z0 lam0 dl];  c = 1: sigma CG Z0 lam0;  c = 0: nothing.
Usage: python3 theory212.py -> theory212_out.txt"""
import os, sys, math
import numpy as np
from scipy import integrate
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto
import phi212 as Q
G = 0.5772156649015329; Z0, Z1 = -0.5, -0.5 * math.log(2 * math.pi)
P = primes_upto(10 ** 7)[1:].astype(float)
def omega(y, reg):
    if reg == 'TOTAL': return np.where(y <= 1, 0.25, np.where(y <= 2, (2 - y) / 4, 0.0))
    lo = np.maximum((1 - y) / 2, 0.75 * y); hi = (2 - y) / 2; return np.where(hi > lo, (hi - lo) / 2, 0.0)
def kernel(reg):
    W0 = integrate.quad(lambda y: omega(y, reg), 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
    W1 = integrate.quad(lambda y: omega(y, reg) * math.log(y), 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
    return 0.5 * math.log(2) * W0, 0.25 * math.log(2) * (2 * W1 - 3 * math.log(2) * W0)
def const(kind, c):
    a0, a1 = Q.local(P, kind); rho = a1 / a0
    CG = 16 * math.exp(np.sum(np.log(a1 * (1 - 1 / P) ** c))) * 0.5 ** c
    dl = c * math.log(2) + float(np.sum(np.log(P) * (c / (P - 1) - (rho - 1) / rho))) + c * G
    return CG, dl
def formula(reg):
    lam0, lam1 = kernel(reg); a = b = 0.0; parts = {}
    for sigma, kind in Q.TERMS_E:
        a0, a1 = Q.local(np.array([1e6 + 3]), kind); c = round(float((a1 / a0 - 1)[0] * (1e6 + 3)))
        if c == 2:
            CG, dl = const(kind, 2); a += sigma * CG * Z0 * lam0; t = sigma * CG * (Z1 * lam0 + Z0 * lam1 + Z0 * lam0 * dl)
        elif c == 1:
            CG, _ = const(kind, 1); t = sigma * CG * Z0 * lam0
        else: t = 0.0
        parts[kind[1]] = (c, t); b += t
    return a, b, parts
if __name__ == '__main__':
    out = [provenance_line()]
    for reg in ('TOTAL', 'UP'):
        a, b, parts = formula(reg)
        out.append(f'{reg}: num/N^2 = {a:.6f} ln N {b:+.6f}; terms (pole order, constant): ' + ', '.join(f'{k} ({c}, {t:+.5f})' for k, (c, t) in parts.items()))
    Pi = float(np.prod(1 + 1 / (P - 1) ** 3)); out.append(f'prod_(odd l) (1 + 1/(l-1)^3) = {Pi:.6f}')
    for N, red in ((1e4, 2.048348), (4e4, 2.413620)):
        a, b, _ = formula('TOTAL'); out.append(f'check N = {N:.0e}: formula {a * math.log(N) + b:+.6f}, reduction {red:+.6f}')
    txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'theory212_out.txt'), 'w').write(txt + '\n')
