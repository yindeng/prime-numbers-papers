"""Exp 220: verdicts P0-P4 of pred220.txt from the registered runs (grade220.analyse), plus a post-hoc cross-height check
(a lower bound on the error: neighbouring heights share gaps in d/N1 bins and near pairs from nested ranges x < N/2):
per bin, the sample variance of TOTAL D4 over the three heights (disjoint N ranges) against the mean
squared gap-group and N-block errors. -> verdict220_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from grade220 import analyse, check219
HS = ['500000', '1000000', '2000000']; A = {t: analyse(t) for t in HS}
def get(t, k):
    r, keys, f, sb, sg, sc = A[t]; i = keys.index(k); return f[i], sb[i], sg[i], sc[i]
out = [provenance_line()]
out.append('P0: ' + '; '.join(f'{t}: {check219(A[t][0])}' for t in HS))
rat = [get(t, f'TOTAL bin{i}')[2] / get(t, f'TOTAL bin{i}')[1] for t in HS for i in (5, 6)]
out.append(f'P1: gap-group / N-block se in bins (.02,.05], (.05,.1]: {" ".join(f"{x:.0f}" for x in rat)} -> {"pass" if min(rat) >= 3 else "FAIL"}')
c2 = np.mean([(get(t, f'TOTAL bin{i}')[0] / get(t, f'TOTAL bin{i}')[3]) ** 2 for t in HS for i in range(9)])
out.append(f'P2 (decision): chi2/dof of 27 TOTAL bins, combined errors = {c2:.2f} -> ' + ('calibrated' if 0.5 <= c2 <= 2 else ('overstated (upper bound)' if c2 < 0.5 else 'still understated')))
l = [get(t, 'lobe218') for t in HS]
out.append('P3: TOTAL D4 over d/N1 in (0.01, 0.1]: ' + ', '.join(f'{v:+.4f} +- {c:.4f}' for v, _, _, c in l) + f' -> {"pass" if all(abs(v) <= 2 * c for v, _, _, c in l) else "FAIL"}')
s = [get(t, 'TOTAL all d') for t in HS]
out.append('P4: TOTAL D4 over all d: ' + ', '.join(f'{v:+.4f} (N-block {b:.4f}, gap-group {g:.4f})' for v, b, g, _ in s) + f' -> {"pass" if min(g for _, _, g, _ in s) >= 0.03 else "FAIL"}')
out.append('Post hoc, cross-height scatter (a LOWER bound on the error: heights share gaps and near pairs; sample variance over the 3 heights / mean squared error), TOTAL D4:')
for k in [f'TOTAL bin{i}' for i in range(9)] + ['lobe218', 'TOTAL all d', 'LOW all d', 'UP all d']:
    v = np.array([get(t, k) for t in HS]); var = v[:, 0].var(ddof=1)
    out.append(f'  {k:12s} values {" ".join(f"{x:+.4f}" for x in v[:, 0])}; var / N-block^2 {var / (v[:, 1] ** 2).mean():7.1f}, var / gap-group^2 {var / (v[:, 2] ** 2).mean():.3f}')
v = np.array([[get(t, f'TOTAL bin{i}') for t in HS] for i in range(9)]); var = v[..., 0].var(1, ddof=1)
out.append(f'  pooled over the 9 bins: var / N-block^2 {var.mean() / (v[..., 1] ** 2).mean():.1f}, var / gap-group^2 {var.mean() / (v[..., 2] ** 2).mean():.3f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'verdict220_out.txt'), 'w').write(txt + '\n')
