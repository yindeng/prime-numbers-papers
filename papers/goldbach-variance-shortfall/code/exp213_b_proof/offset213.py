"""Exp 213: locate exp 211's -0.002 constant offset (z = 7). Per term of the diagonal profile Phi (P4 'd4' sign -1, P3a +1,
P3b +1, P2 -1; small primes l <= z use the four-slot kind '4'), compute sum_t Phi_X(t) Omega(t) / N^2 with primelab.bprofile
and compare with that term's predicted ln N coefficient and constant (Mellin residues, as in exp 211's theory211.py).
Usage: python3 offset213.py Z N1,N2,...  -> stdout"""
import os, sys, math
import numpy as np
from scipy import integrate
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line, bprofile as P
G = 0.5772156649015329; Z0, Z1 = -0.5, -0.5 * math.log(2 * math.pi)
om = lambda y: np.where(y <= 1, 0.25, np.where(y <= 2, (2 - y) / 4, 0.0))
W0 = integrate.quad(om, 0, 2, points=[1], limit=200)[0]; W1 = integrate.quad(lambda y: om(y) * math.log(y), 0, 2, points=[1], limit=200)[0]
o0, oR = W0 / 4, (W1 - math.log(2) * W0) / 4
PR = P.lprimes()
def kinds(z):
    return [(-1, '4', '4'), (+1, '4', '3a'), (+1, '4', '3b'), (-1, '4', None)]
def pred(z, small, large, sign, c):
    sm, lg = PR[PR <= z], PR[PR > z]
    a0s, a1s = P.local(sm, small)
    if large is None: a0l = a1l = np.ones_like(lg)
    else: a0l, a1l = P.local(lg, large)
    l = np.concatenate([sm, lg]); a0 = np.concatenate([a0s, a0l]); a1 = np.concatenate([a1s, a1l]); rho = a1 / a0
    if c == 0:
        H0 = 16 * math.exp(np.sum(np.log(a1))); return 0.0, sign * H0 * Z0 * o0
    CG = 16 * math.exp(np.sum(np.log(a1 * (1 - 1 / l)))) * 0.5
    dl = math.log(2) + float(np.sum(np.log(l) * (1 / (l - 1) - (rho - 1) / rho))) + G
    return sign * CG * Z0 * o0, sign * CG * (Z1 * o0 + Z0 * oR + Z0 * o0 * dl)
if __name__ == '__main__':
    z = int(sys.argv[1]); Ns = [int(float(x)) for x in sys.argv[2].split(',')]
    print(provenance_line())
    C = {'4': 1, '3a': 1, '3b': 0, None: 0}
    for sign, small, large in kinds(z):
        a, b = pred(z, small, large, sign, C[large]); row = []
        for N in Ns:
            T = N; lm, lgb = P.logmean(small, large, z)
            g = P.gtab(T, z, small, None) * (P.gtab(T, z, None, large) if large else 1.0)
            ph = sign * 16 * (math.exp(lm - lgb) * g - math.exp(lm)); ph[0] = 0
            v = float((ph * P.Omega(N, 2 * N, 'TOTAL')).sum()) / N ** 2
            row.append(f'N={N:.0e} {v:+.6f} dev {v - (a * math.log(N) + b):+.6f}')
        print(f'z={z} term {large}: predicted {a:+.6f} ln N {b:+.6f} | ' + ' | '.join(row), flush=True)
