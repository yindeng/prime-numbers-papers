"""Exp 211 (descriptive): B = 2 num / D(N) from the reduction (asym211 json files), TOTAL and UP, bands [N, 2N).
Usage: python3 table211.py -> table211_out.txt"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
sys.argv = ['theory211.py', 'TOTAL']; ns = {'__file__': os.path.join(HERE, 'theory211.py'), '__name__': 'x'}
exec(open(os.path.join(HERE, 'theory211.py')).read(), ns); D = ns['Dasym']
red = {}
for t in ('reg7', 'reg3', 'reg8'): red.update(json.load(open(os.path.join(HERE, f'asym211_{t}.json'))))
out = [provenance_line(), 'B from the reduction, diag = D(N) (exact diag is 0.9994-0.9995 of D at 1e6-2e6)', 'z    ' + '  '.join(f'{"N=%.0e TOTAL / UP" % N:>24s}' for N in (1e7, 3e7, 1e8))]
for z in (7, 13, 31, 61, 101):
    out.append(f'{z:3d}  ' + '  '.join(f'{2 * red[f"{N:.0e}_{z}"]["tot"] * N * N / D(N):.5f} / {2 * red[f"{N:.0e}_{z}"]["up"] * N * N / D(N):.5f}'.rjust(24) for N in (1e7, 3e7, 1e8)))
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'table211_out.txt'), 'w').write(txt + '\n')
