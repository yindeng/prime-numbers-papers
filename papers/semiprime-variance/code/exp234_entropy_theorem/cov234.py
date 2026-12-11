"""Exp 234: measured c_k = -Cov(N_1, N_k) L / Y (k = 2, 3, 4) on exp 229's set A window counts, against pred234_values.txt
(registered P1-P3). Detrending: quadratic in the window index; errors: 20 contiguous blocks.  usage: python3 cov234.py <exp229 data dir>"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

d = sys.argv[1]; print(provenance_line())
pred = {}
for l in open('pred234_values.txt'):
    if l.startswith('h'):
        f = l.split(); pred[(int(f[0][1:]), float(f[1]), int(f[3]))] = (float(f[4]), float(f[5]))
N = {9: 2e8, 11: 1e9, 13: 1e9, 15: 1e9}
rows = []
print('cell   theta  k   c_meas            c_pred   c_lim    dev/sig  P1    closer')
for th in (0.2, 0.3, 0.4):
    for e in (9, 11, 13, 15):
        x0 = 10.0 ** e; Y = round(x0 ** th); L = math.log(x0 + N[e] / 2)
        W = np.fromfile(os.path.join(d, f'h{e}.Y{Y}.bin'), dtype=np.uint32).reshape(-1, 4).astype(float)
        M = len(W); t = np.linspace(-1, 1, M); A = np.vstack([np.ones(M), t, t * t]).T
        R = [W[:, k] - A @ np.linalg.lstsq(A, W[:, k], rcond=None)[0] for k in range(4)]
        for k in (2, 3, 4):
            pr = R[0] * R[k - 1]; c = -pr.sum() / (M - 3) * L / Y
            cb = np.array([-b.mean() * L / Y for b in np.array_split(pr, 20)]); s = cb.std(ddof=1) / math.sqrt(20)
            cp, cl = pred[(e, th, k)]
            ok = abs(c - cp) <= 3 * s + 0.015; closer = abs(c - cp) < abs(c - cl)
            rows.append((e, th, k, c, s, cp, cl, ok, closer))
            print(f'h{e:<3d}  {th:.1f}  {k}  {c:+.4f} +- {s:.4f}  {cp:+.4f}  {cl:+.4f}  {(c - cp) / s:+6.2f}  {"pass" if ok else "FAIL"}  {closer}')
print(f'\nP1: {sum(r[7] for r in rows)}/36 (registered >= 32)')
print(f'P2: {sum(r[8] for r in rows)}/36 closer to finite-x than to the limit (registered >= 30)')
p3 = [r[3] < 0 for r in rows if r[2] == 4 and r[1] in (0.3, 0.4)] + [r[3] > 0 for r in rows if r[2] == 4 and r[1] == 0.2]
print(f'P3: {sum(p3)}/{len(p3)} sign checks (registered >= 11)')
