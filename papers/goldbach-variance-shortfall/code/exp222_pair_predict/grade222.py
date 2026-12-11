"""Exp 222: measured D4 (TOTAL, LOW = bands p/N < 0.3, UP) by d bin from run222 against pair222's registered prediction;
also measured D173 - prediction against B. Verdicts as in pred222.txt. Usage: python3 grade222.py [N1] -> grade222_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
N1 = int(float(sys.argv[1])) if len(sys.argv) > 1 else 4000000
r = np.load(os.path.join(HERE, f'run222_{N1}.npz')); p = np.load(os.path.join(HERE, f'pair222_{N1}.npz'))
a = r['acc'].sum(0); dg = float(r['diag'])                       # bands x bins x stats
D4 = 2 * (a[..., I['M4N']] - a[..., I['Q']]) / dg; B = 2 * (a[..., I['M173']] - a[..., I['M4N']]) / dg
meas = {'TOTAL': D4.sum(0), 'LOW': D4[:6].sum(0), 'UP': D4[6:].sum(0)}; Bs = {'TOTAL': B.sum(0), 'LOW': B[:6].sum(0), 'UP': B[6:].sum(0)}
out = [provenance_line(), f'N in [{N1}, {int(r["N2"])}), diag (run) {dg:.6e} vs (pair222) {float(p["diag"]):.6e}; columns per bin: measured D4 | predicted | B']
cells = []; ok = 0; n = 0
for k in ('TOTAL', 'LOW', 'UP'):
    pr = p[f'D4pred_{k}']; m = meas[k]
    out.append(f'  {k:5s} ' + '  '.join(f'{x:+.4f}|{y:+.4f}|{b:.4f}' for x, y, b in zip(m, pr, Bs[k])))
    out.append(f'        all d: measured {m.sum():+.4f}, predicted {pr.sum():+.4f}, diff {m.sum() - pr.sum():+.4f}')
    for b in range(8):
        cells.append((m[b], pr[b])); n += 1; ok += abs(m[b] - pr[b]) <= 0.003
x = np.array(cells); cr = np.corrcoef(x[:, 0], x[:, 1])[0, 1]
out.append(f'P1 (decision): bins 0-7 of TOTAL, LOW, UP: {ok}/{n} cells within 0.003; corr {cr:.3f} -> ' + ('pass' if ok >= 22 and cr >= 0.9 else 'FAIL'))
d8 = [abs(meas[k][8] - p[f'D4pred_{k}'][8]) for k in ('TOTAL', 'LOW')]; dall = [abs(meas[k].sum() - p[f'D4pred_{k}'].sum()) for k in ('TOTAL', 'LOW', 'UP')]
out.append(f'P2: bin 8 (TOTAL, LOW) and all-d (TOTAL, LOW, UP) within 0.01: {"pass" if max(d8 + dall) <= 0.01 else "FAIL"} (max {max(d8 + dall):.4f})')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade222_out.txt'), 'w').write(txt + '\n')
