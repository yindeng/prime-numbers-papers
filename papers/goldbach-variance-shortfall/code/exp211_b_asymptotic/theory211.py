"""Exp 211: asymptotic formula for exp 207's B (bands [N, 2N), region TOTAL or UP), from the one-dimensional reduction
num = sum_v Psi(v) Lambda(v) + sum_t Phi(t) Omega(t) by Mellin transforms (see the note):
  num / N^2 = (alpha + alpha_Phi(z)) ln N + beta(z) + O(N^{-1/2+eps}),
  alpha = ln2 * W0 (W0 = int omega; TOTAL 3/8, UP 0.15), from the four-slot e-profile (c = 2 pole; A_yes (1-1/l)^2 = 1);
  beta(z) = beta_P4 + beta_P3(z) + beta_Phi(z); diag ~ D(N) = int_N^{2N} x (ln^2 x / 2 - ln x + 1 - pi^2/12) dx (PNT).
Usage: python3 theory211.py [REGION]   -> theory211_REGION_out.txt"""
import os, sys, math
import numpy as np
from scipy import integrate
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto
def s(l, nu, n): return (1 - nu / l) / (1 - 1 / l) ** n
LOG2PI = math.log(2 * math.pi); Z0, Z1 = -0.5, -0.5 * LOG2PI          # zeta(0), zeta'(0)
REG = sys.argv[1] if len(sys.argv) > 1 else 'TOTAL'

def omega(y):
    if REG == 'TOTAL': return np.where(y <= 1, 0.25, np.where(y <= 2, (2 - y) / 4, 0.0))
    lo = np.maximum((1 - y) / 2, 0.75 * y); hi = (2 - y) / 2                                         # UP: 4x >= 3s
    return np.where(hi > lo, (hi - lo) / 2, 0.0)
W0 = integrate.quad(omega, 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
W1 = integrate.quad(lambda y: omega(y) * math.log(y), 0, 2, points=[0.4, 0.8, 1], limit=200)[0]
lam0 = 0.5 * math.log(2) * W0                                     # lambda~(0) = int lambda(x) dx / x, lambda(x) = 1/2 int_{2x}^{4x} omega
lam1 = 0.25 * math.log(2) * (2 * W1 - 3 * math.log(2) * W0)       # lambda~'(0)
o0, oR = W0 / 4, (W1 - math.log(2) * W0) / 4                      # o~(s) = o0 / s + oR + O(s), o(x) = 1/4 int_{2x}^inf omega

P = primes_upto(10 ** 7)[1:].astype(float)                        # odd primes (sums converge like log l / l^2)
def A(kind, l):
    if kind == 'e4': return (s(l, 2, 4) + 2 * s(l, 3, 4) + (l - 3) * s(l, 4, 4)) / l, (s(l, 1, 4) + (l - 1) * s(l, 2, 4)) / l
    if kind == 'e3': return (2 * s(l, 2, 3) + (l - 2) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 2, 3)) / l
    if kind == 'd4': return (2 * s(l, 2, 4) + s(l, 3, 4) + (l - 3) * s(l, 4, 4)) / l, (s(l, 1, 4) + (l - 1) * s(l, 3, 4)) / l
    if kind == 'd3a': return (2 * s(l, 2, 3) + (l - 2) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 2, 3)) / l
    if kind == 'd3b': return (3 * s(l, 2, 3) + (l - 3) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 3, 3)) / l
    if kind == 'one': return np.ones_like(l), np.ones_like(l)

def parts(z, small, large, c):
    """for the product with local kind `small` at l <= z and `large` at l > z: C*Ghat(0) (C = 16 prod A_no; Ghat(0) =
    lim s^c H(s), including p = 2 with rho = 1) and Ghat'(0)/Ghat(0) (Euler-product part plus c * gamma)."""
    sm, lg = P[P <= z], P[P > z]
    a0s, a1s = A(small, sm); a0l, a1l = A(large, lg)
    l = np.concatenate([sm, lg]); a1 = np.concatenate([a1s, a1l]); rho = a1 / np.concatenate([a0s, a0l])
    CG = 16 * math.exp(np.sum(np.log(a1 * (1 - 1 / l) ** c))) * 0.5 ** c
    dlog = c * math.log(2) / 1.0 + np.sum(np.log(l) * (c / (l - 1) - (rho - 1) / rho)) + c * 0.5772156649015329
    # Ghat(s) = (s zeta(s+1))^c G(s), s zeta(s+1) = 1 + gamma s + ...: the c*gamma term
    return CG, dlog

def theory(z):
    out = {}
    CG, dl = parts(z, 'e4', 'e4', 2)                               # Psi, P4 (sign -1), c = 2
    out['alpha'] = -CG * Z0 * lam0
    out['b_P4'] = -CG * (Z1 * lam0 + Z0 * lam1 + Z0 * lam0 * dl)
    CG3, _ = parts(z, 'e4', 'e3', 1)                               # Psi, P3a + P3b (sign +1), c = 1
    out['b_P3'] = 2 * CG3 * Z0 * lam0
    aP, bP = 0.0, 0.0                                              # Phi: P4d (-1, c=1), P3a (+1, c=1), P3b (+1, c=0), P2 (-1, c=0)
    for sign, small, large, c in ((-1, 'd4', 'd4', 1), (+1, 'd4', 'd3a', 1), (+1, 'd4', 'd3b', 0), (-1, 'd4', 'one', 0)):
        CGx, dlx = parts(z, small, large, c)
        if c == 1:
            aP += sign * CGx * Z0 * o0; bP += sign * CGx * (Z1 * o0 + Z0 * oR + Z0 * o0 * dlx)
        else:
            bP += sign * CGx * Z0 * o0
    out['alpha_Phi'], out['b_Phi'] = aP, bP
    return out

def Dasym(N):
    f = lambda x: x * (0.5 * math.log(x) ** 2 - math.log(x) + 1 - math.pi ** 2 / 12)
    return integrate.quad(f, N, 2 * N, limit=200)[0]

if __name__ == '__main__':
    lines = [provenance_line(), f'region {REG}: int omega = {W0:.6f}, int omega ln y = {W1:.6f}; alpha = ln2 * W0 = {math.log(2) * W0:.6f}']
    for z in (7, 11, 13, 19, 31, 61, 101):
        t = theory(z); beta = t['b_P4'] + t['b_P3'] + t['b_Phi']
        lines.append(f'z = {z:3d}: alpha {t["alpha"]:.6f}  alpha_Phi {t["alpha_Phi"]:+.6f}  beta = b_P4 {t["b_P4"]:+.5f} + b_P3 {t["b_P3"]:+.5f} '
                     f'+ b_Phi {t["b_Phi"]:+.5f} = {beta:+.5f};  prod_(3<=l<=z) l/(l-1) = {np.prod([l / (l - 1) for l in P[P <= z]]):.5f}')
    for N, dg in ((10 ** 6, 130933501845613.33), (2 * 10 ** 6, 580281367356695.1)):
        lines.append(f'diag check N = {N:.0e}: exact {dg:.6e}  D(N) {Dasym(N):.6e}  ratio {dg / Dasym(N):.6f}')
    txt = '\n'.join(lines); print(txt); open(os.path.join(HERE, f'theory211_{REG}_out.txt'), 'w').write(txt + '\n')
