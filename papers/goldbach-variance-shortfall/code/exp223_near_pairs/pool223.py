"""Exp 223, post hoc: the shortfall's all-d accounting pooled over the five heights (plain means; se of a mean from the
per-height jackknife se, treating heights as independent, which they are not quite: near windows overlap).
Also the systematic HL window-variance piece from win223_out.txt. Usage: python3 pool223.py -> pool223_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from ana223 import analyse
H = [500000, 1000000, 2000000, 3000000, 4000000]; out = [provenance_line(), 'Mean over N1 = 5e5, 1e6, 2e6, 3e6, 4e6 (bands [N1, 1.1 N1)), all d, units of the diagonal:']
for k in ('TOTAL', 'LOW', 'UP'):
    rows = [analyse(n)[1][k] for n in H]
    g = lambda f: np.array([f(r) for r in rows])
    D173, B, far, near, R = g(lambda r: r['D173'].sum()), g(lambda r: r['B'].sum()), g(lambda r: r['far'].sum()), g(lambda r: r['farnear'].sum() - r['far'].sum()), g(lambda r: r['R'].sum())
    sR = g(lambda r: r['seall']); sD = g(lambda r: r['seD4all'])
    m = lambda x: f'{x.mean():+.4f}'
    out.append(f'  {k:5s} D173 {m(D173)} +- {np.sqrt((sD ** 2).sum()) / len(H):.4f} (scatter {D173.std(ddof=1) / np.sqrt(len(H)):.4f})  = B {m(B)}  + far {m(far)} (heights '
               + ' '.join(f'{x:+.4f}' for x in far) + f')  + near {m(near)}  + remainder {m(R)} +- {np.sqrt((sR ** 2).sum()) / len(H):.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'pool223_out.txt'), 'w').write(txt + '\n')
