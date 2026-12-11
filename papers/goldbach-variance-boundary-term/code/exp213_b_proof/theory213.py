"""Exp 213: exp 211's asymptotic constants recomputed (independent code, primelab.bprofile local factors) with the boundary
term of the diagonal profile that exp 211 missed: the t-sum starts at t = 1 and Omega(0) = N^2 o(0) != 0, so each diagonal
term's mean part contributes + o(0)/2 * sign * 16 * mean_X; in total  Delta b_Phi = 8 o0 sum_X sign_X mean_X
= -2 W0 Sig2s(z) (Sig2L(z) - 1). (The e-profile has no such term: Lambda(0) = N^2 lambda(0) = 0.)
Usage: python3 theory213.py Z1,Z2,.. N  -> prints old and corrected num/N^2 (TOTAL, UP)"""
import os, sys, math
import numpy as np
from scipy import integrate
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import bprofile as P
G = 0.5772156649015329; Z0, Z1 = -0.5, -0.5 * math.log(2 * math.pi)
PR = P.lprimes()
def omega(y, reg):
    if reg == 'TOTAL': return np.where(y <= 1, 0.25, np.where(y <= 2, (2 - y) / 4, 0.0))
    lo = np.maximum((1 - y) / 2, 0.75 * y); hi = (2 - y) / 2; return np.where(hi > lo, (hi - lo) / 2, 0.0)
def kern(reg):
    W0 = integrate.quad(lambda y: omega(y, reg), 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
    W1 = integrate.quad(lambda y: omega(y, reg) * math.log(y), 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
    return dict(W0=W0, lam0=0.5 * math.log(2) * W0, lam1=0.25 * math.log(2) * (2 * W1 - 3 * math.log(2) * W0), o0=W0 / 4, oR=(W1 - math.log(2) * W0) / 4)
def arrays(z, small, large):
    sm, lg = PR[PR <= z], PR[PR > z]
    a0s, a1s = P.local(sm, small) if len(sm) else (np.array([]), np.array([]))
    a0l, a1l = P.local(lg, large) if large else (np.ones_like(lg), np.ones_like(lg))
    l = np.concatenate([sm, lg]); return l, np.concatenate([a0s, a0l]), np.concatenate([a1s, a1l])
def consts(l, a0, a1, c):
    rho = a1 / a0; mean = math.exp(float(np.sum(np.log(a0 * (1 - 1 / l) + a1 / l))))
    if c == 0: return 16 * math.exp(float(np.sum(np.log(a1)))), None, mean
    CG = 16 * math.exp(float(np.sum(np.log(a1 * (1 - 1 / l) ** c)))) * 0.5 ** c
    dl = c * math.log(2) + float(np.sum(np.log(l) * (c / (l - 1) - (rho - 1) / rho))) + c * G
    return CG, dl, mean
def formula(z, reg):
    K = kern(reg); a = b = 0.0; corr = 0.0
    for sign, small, large, c in ((-1, 'e4', 'e4', 2), (+1, 'e4', 'e3', 1), (+1, 'e4', 'e3', 1)):       # e-profile (P2: no N^2 term)
        CG, dl, _ = consts(*arrays(z, small, large), c)
        if c == 2: a += sign * CG * Z0 * K['lam0']; b += sign * CG * (Z1 * K['lam0'] + Z0 * K['lam1'] + Z0 * K['lam0'] * dl)
        else: b += sign * CG * Z0 * K['lam0']
    for sign, small, large, c in ((-1, '4', '4', 1), (+1, '4', '3a', 1), (+1, '4', '3b', 0), (-1, '4', None, 0)):   # diagonal profile
        X, dl, mean = consts(*arrays(z, small, large), c)
        if c == 1: a += sign * X * Z0 * K['o0']; b += sign * X * (Z1 * K['o0'] + Z0 * K['oR'] + Z0 * K['o0'] * dl)
        else: b += sign * X * Z0 * K['o0']
        corr += 8 * K['o0'] * sign * mean
    return a, b, corr
if __name__ == '__main__':
    zs = [int(x) for x in sys.argv[1].split(',')]; N = float(sys.argv[2])
    for z in zs:
        for reg in ('TOTAL', 'UP'):
            a, b, corr = formula(z, reg)
            print(f'z={z:3d} {reg:5s}: a {a:.6f} b {b:+.6f} boundary term {corr:+.6f}; at N={N:.0e}: old {a * math.log(N) + b:+.6f} corrected {a * math.log(N) + b + corr:+.6f}')
