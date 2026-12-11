"""Exp 223: the registered prediction at N in [3e6, 3.3e6): D4_pred = -(2/diag)(far + near) per region and d bin from
terms223_3000000.npz (no 4-point count used). Usage: python3 pred223.py [N1] -> pred223_table.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, diag
N1 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 3000000
t = np.load(os.path.join(HERE, f'terms223_{N1}.npz')); N2 = int(t['N2']); dg = diag(Tables(N2, 13), N1, N2)
f = {k: t[f'far_{k}'].sum(0) for k in ('TOTAL', 'UP')}; n = {k: t[f'near_{k}'].sum(0) for k in ('TOTAL', 'UP')}
f['LOW'] = f['TOTAL'] - f['UP']; n['LOW'] = n['TOTAL'] - n['UP']
L = [provenance_line(), f'terms {t["provenance"]}; N in [{N1}, {N2}), diag {dg:.6e}; D4 predicted (far + near) and far alone, by d/N1 bin']
for k in ('TOTAL', 'LOW', 'UP'):
    pf = -2 * f[k] / dg; pn = -2 * n[k] / dg
    L.append(f'  {k:5s} far+near ' + ' '.join(f'{v:+.4f}' for v in pf + pn) + f'   all d {(pf + pn).sum():+.4f}')
    L.append(f'        far      ' + ' '.join(f'{v:+.4f}' for v in pf) + f'   all d {pf.sum():+.4f}')
txt = '\n'.join(L); print(txt); open(os.path.join(HERE, 'pred223_table.txt'), 'w').write(txt + '\n')
