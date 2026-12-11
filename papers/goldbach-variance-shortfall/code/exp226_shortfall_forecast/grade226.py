"""Exp 226: grade pred226.txt from run226_6000000.npz: measured D173 = 2(M173 - Q)/diag and B = 2(M173 - M4N)/diag, all d,
TOTAL and UP (bands p/N >= 0.3), with the 20-block N jackknife se of D173. Usage: python3 grade226.py -> grade226_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
r = np.load(os.path.join(HERE, 'run226_6000000.npz')); A = r['acc']; db = r['diagb']; nb = len(db)
FC = {'TOTAL': (0.0135, 0.0222, 0.02563), 'UP': (0.0068, 0.0096, 0.00908)}
out = [provenance_line(), f'run {r["provenance"]}; N in [{int(r["N1"])}, {int(r["N2"])})']
res = {}
for k, s in (('TOTAL', slice(None)), ('UP', slice(6, None))):
    a = A[:, s].sum(1).sum(1)                                   # block x stat
    num = 2 * (a[:, I['M173']] - a[:, I['Q']]); numB = 2 * (a[:, I['M173']] - a[:, I['M4N']])
    D = num.sum() / db.sum(); B = numB.sum() / db.sum()
    th = np.array([(num.sum() - num[b]) / (db.sum() - db[b]) for b in range(nb)]); se = np.sqrt((nb - 1) / nb * ((th - th.mean()) ** 2).sum())
    fc, tol, Bf = FC[k]; res[k] = (D, B, fc, tol, Bf, se)
    out.append(f'  {k:5s}: measured D173 {D:+.4f} (jackknife se {se:.4f}); forecast {fc:+.4f} +- {tol:.4f}; B measured {B:+.5f} vs forecast {Bf:.5f} ({100 * (B / Bf - 1):+.2f}%); D173 - B {D - B:+.4f}')
D, B, fc, tol, Bf, se = res['UP']; p1 = abs(D - fc) <= tol
out.append(f'P1 (decision): UP |D173 - forecast| = {abs(D - fc):.4f} <= {tol} -> ' + ('pass' if p1 else 'FAIL'))
D, B, fc, tol, Bf, se = res['TOTAL']; p2 = abs(D - fc) <= tol
out.append(f'P2: TOTAL |D173 - forecast| = {abs(D - fc):.4f} <= {tol} -> ' + ('pass' if p2 else 'FAIL'))
p3 = all(abs(res[k][1] / res[k][4] - 1) <= 0.01 for k in res)
out.append('P3: B within 1% of forecast in TOTAL and UP -> ' + ('pass' if p3 else 'FAIL'))
p4 = res['TOTAL'][0] - res['TOTAL'][1] < 0
out.append(f'P4 (weak): TOTAL D173 - B < 0 (a cancellation present): {res["TOTAL"][0] - res["TOTAL"][1]:+.4f} -> ' + ('pass' if p4 else 'FAIL'))
for k in res:
    D, B, fc, tol, Bf, se = res[k]
    out.append(f'  descriptive {k}: distance to forecast {D - fc:+.4f}; to "B alone" {D - B:+.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade226_out.txt'), 'w').write(txt + '\n')
