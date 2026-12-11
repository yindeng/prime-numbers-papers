"""Exp 211: B from the asymptotic formula (theory211.py), bands [N, 2N):
B(N, z) = 2 N^2 [(alpha + alpha_Phi(z)) ln N + beta(z)] / D(N), D(N) = int_N^{2N} x (ln^2 x / 2 - ln x + 1 - pi^2/12) dx.
Prints num/N^2 and B at the heights to be compared, the height ratios, and the peak of B in N for each z.
Usage: python3 predB211.py -> predB211_out.txt"""
import os, sys, math, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from scipy import optimize
ZS = (7, 13, 31, 61, 101)
def load(reg):
    sys.argv = ['theory211.py', reg]; ns = {'__file__': os.path.join(HERE, 'theory211.py'), '__name__': 'x'}
    exec(open(os.path.join(HERE, 'theory211.py')).read(), ns); return ns
out = [provenance_line()]
for reg in ('TOTAL', 'UP'):
    T = load(reg); th = {z: T['theory'](z) for z in ZS}
    def numN2(N, z): t = th[z]; return (t['alpha'] + t['alpha_Phi']) * math.log(N) + t['b_P4'] + t['b_P3'] + t['b_Phi']
    def B(N, z): return 2 * N * N * numN2(N, z) / T['Dasym'](N)
    out.append(f'\n{reg}: formula num/N^2 and B')
    for z in ZS:
        out.append(f'  z={z:3d}: ' + '  '.join(f'N={N:.0e} num/N^2 {numN2(N, z):+.4f} B {B(N, z):+.5f}' for N in (1e6, 1e7, 3e7, 1e8)))
    for z in ZS:
        f = lambda L: -B(math.exp(L), z); r = optimize.minimize_scalar(f, bounds=(8, 60), method='bounded')
        out.append(f'  z={z:3d}: R(1e6 -> 1e7) {B(1e7, z) / B(1e6, z):.4f}  R(1e7 -> 1e8) {B(1e8, z) / B(1e7, z):.4f}  '
                   f'peak of B at N* = {math.exp(r.x):.2e} (B* = {-r.fun:.5f}); B at N = 1e20: {B(1e20, z):.5f}; ln2/ln N there {math.log(2) / math.log(1e20):.5f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'predB211_out.txt'), 'w').write(txt + '\n')
