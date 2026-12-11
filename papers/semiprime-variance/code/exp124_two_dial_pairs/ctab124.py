"""Exp 124: measured (R/S - 1) * L at 1e8..1e16 vs the size-shift c (post hoc table for the note)."""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from ana124 import load, sums, B, HS
from sing124 import singular
from corr124 import c_corr

print(provenance_line())
H = ['1e8', '1e10', '1e12', '1e14', '1e16']
tabs = {t: load('hist', t) for t in H}
print('h  z     w     ' + '  '.join(f'{t:>6}' for t in H) + '   size-shift c')
for k, h in enumerate(HS):
    for z, w in [(0.25, 0.25), (0.5, 0.5), (1.5, 1.5), (0.5, 1.5), (1.25, 0.75)]:
        row = []
        for t in H:
            N = tabs[t][:, k].sum(0); A, Bw, P = sums(N, z, w)
            row.append(((P * B / (A * Bw) / singular(z, w, h) - 1) * np.log(float(t) + B / 2)).real)
        print(f'{h:<2} {z:<5} {w:<5} ' + '  '.join(f'{r:6.3f}' for r in row) + f'   {c_corr(z, w, h, P=10**5).real:6.3f}')
