"""Exp 231 P3: c = -Cov(N_1, N_2) log x / Y from exp 229's set A window counts (cnt229 output: uint32 [M][4]),
both counts detrended by a quadratic in the window index (as primelab.winvar.detrended_V), block errors (20 blocks).
usage: python3 cov231.py <exp 229 data dir>"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from law231 import entropy

d = sys.argv[1]; print(provenance_line())
plan = [(9, 1e9, 2e8), (11, 1e11, 1e9), (13, 1e13, 1e9), (15, 1e15, 1e9)]
print(' h  theta       Y        M   c_meas            H(theta)  c-H      ln2-c   pass')
ok = []
for th in (0.2, 0.3, 0.4):
    for e, x0, N in plan:
        Y = round(x0 ** th); fn = os.path.join(d, f'h{e}.Y{Y}.bin')
        if not os.path.exists(fn): continue
        W = np.fromfile(fn, dtype=np.uint32).reshape(-1, 4).astype(float)
        M = len(W); t = np.linspace(-1, 1, M); A = np.vstack([np.ones(M), t, t * t]).T
        R = [W[:, k] - A @ np.linalg.lstsq(A, W[:, k], rcond=None)[0] for k in (0, 1)]
        pr = R[0] * R[1]; L = math.log(x0 + N / 2)
        c = -pr.sum() / (M - 3) * L / Y
        nb = 20; cb = np.array([-b.mean() * L / Y for b in np.array_split(pr, nb)]); s = cb.std(ddof=1) / math.sqrt(nb)
        H = entropy(th); p = abs(c - H) < 0.08 and (th != 0.2 or c < 0.60)
        if th in (0.2, 0.3): ok.append(p)
        print(f'{e:2d}  {th:.1f}  {Y:8d} {M:8d}   {c:.4f} +- {s:.4f}   {H:.4f}  {c - H:+.4f}  {math.log(2) - c:+.4f}  {"pass" if p else "FAIL"}' + ('' if th in (0.2, 0.3) else '  (not registered)'))
print(f'P3: {sum(ok)}/{len(ok)} registered cells pass')
