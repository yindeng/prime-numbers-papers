"""Exp 359 post-hoc diagnostic: stride dependence of Var/mean and c3/c1 at 1e10 (diag359_S*.txt). Usage: python3 diagan359.py"""
import numpy as np, model359 as m
from grade359 import stats
k, T2, T3, _ = m.series_tables(1100)
for S in (10, 7, 1):
    bl = {}
    for l in open(f'diag359_S{S}.txt'):
        v = list(map(int, l.split())); bl.setdefault(v[0], []).append(np.array(v[2:], dtype=object))
    for H, b in sorted(bl.items()):
        b = np.array(b, dtype=object); tot = b.sum(0); f = stats(tot)
        jk = np.array([stats(tot - b[i]) for i in range(len(b))]); sd = np.sqrt(49 / 50 * ((jk - jk.mean(0))**2).sum(0))
        P, R3 = m.PR(H, k, T2, T3); a = m.mixture(H, 10**10, 10**9, P, R3)
        vm, c3 = float(a['k2'] / a['k1']), float(a['c3'] / a['c1'])
        print(f"S={S:2d} H={H:4d}  Var/mean {f[1]:.4f} (HL {vm:.4f}, diff {f[1]-vm:+.4f} +- {sd[1]:.4f})   c3/c1 {f[2]:.4f} (HL {c3:.4f}, ratio {f[2]/c3:.3f}, z {(f[2]-c3)/sd[2]:+.1f})")
