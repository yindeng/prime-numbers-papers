"""Exp 226: the no-count forecast of the shortfall D173 (all d) at N in [6e6, 6.6e6): B (forecast from exp 211's
reduction values and the measured 10% bands, no count at this height) + the closed-form steady far part with e from zeros
(primelab.windowvar). Usage: python3 forecast226.py -> forecast226_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.windowvar import steady, exact_hl_piece
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
N1, N2 = 6000000, 6600000
# B (z = 13): measured 10% bands 5e5..4e6: TOTAL 0.0259, 0.0260, 0.0259, 0.0259, 0.0258; UP 0.0086, 0.0089, 0.0090, 0.0091, 0.0091
# exp 211's reduction: 1-2e6 0.025943/0.008948, 2-4e6 0.025864/0.009053, 1-2e7 0.025363/0.009109 (TOTAL/UP).
# Log-linear interpolation in ln N between 2-4e6 (mid 3e6) and 1-2e7 (mid 1.5e7) at 6.3e6:
import math
w = (math.log(6.3e6) - math.log(3e6)) / (math.log(1.5e7) - math.log(3e6))
B = {'TOTAL': 0.025864 + w * (0.025363 - 0.025864), 'UP': 0.009053 + w * (0.009109 - 0.009053)}
out = [provenance_line(), f'N in [{N1}, {N2}); B forecast (interpolated, weight {w:.3f}): TOTAL {B["TOTAL"]:.5f}, UP {B["UP"]:.5f}']
for k, (a, b) in {'TOTAL': (0.5, 1.0), 'UP': (0.5, 0.7)}.items():
    fs, e = steady(N1, N2, a, b, gam=gam)
    out.append(f'  {k:5s}: e(N) from zeros {e:.3f}; steady far part {fs:+.4f}; forecast D173 = B + steady = {B[k] + fs:+.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'forecast226_out.txt'), 'w').write(txt + '\n')
