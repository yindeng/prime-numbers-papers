"""Exp 222, post hoc (after grading): the residual measured D4 - pair prediction by region and d bin, in units of the
N-block jackknife se of measured D4 (20 blocks) and of B. Usage: python3 post222.py [N1] -> post222_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
N1 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4000000
r = np.load(os.path.join(HERE, f'run222_{N1}.npz')); p = np.load(os.path.join(HERE, f'pair222_{N1}.npz'))
A, db, dg = r['acc'], r['diagb'], float(r['diag']); nb = A.shape[0]
def stat(a, d, s): return (2 * (a[..., I['M4N']] - a[..., I['Q']]) / d)[s].sum(0), (2 * (a[..., I['M173']] - a[..., I['M4N']]) / d)[s].sum(0)
out = [provenance_line(), f'N in [{N1}, {int(r["N2"])}): residual = measured D4 - predicted, per d bin; se = N-block jackknife of measured D4']
for k, s in (('TOTAL', slice(None)), ('LOW', slice(0, 6)), ('UP', slice(6, None))):
    full, B = stat(A.sum(0), dg, s); res = full - p[f'D4pred_{k}']
    jk = np.array([stat(A.sum(0) - A[b], dg - db[b], s)[0] for b in range(nb)])
    se = np.sqrt((nb - 1) / nb * ((jk - jk.mean(0)) ** 2).sum(0)); ja = jk.sum(1); sa = np.sqrt((nb - 1) / nb * ((ja - ja.mean()) ** 2).sum())
    out += [f'  {k:5s} residual ' + ' '.join(f'{x:+.4f}' for x in res) + f'   all d {res.sum():+.4f}',
            f'        se       ' + ' '.join(f'{x:.4f}' for x in se) + f'   all d {sa:.4f}',
            f'        res/se   ' + ' '.join(f'{x:+5.1f}' for x in res / se) + f'   all d {res.sum() / sa:+.1f}',
            f'        B        ' + ' '.join(f'{x:.4f}' for x in B) + f'   all d {B.sum():.4f} (res/B all d {res.sum() / B.sum():.2f})']
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'post222_out.txt'), 'w').write(txt + '\n')
