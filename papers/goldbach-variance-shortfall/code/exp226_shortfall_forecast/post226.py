"""Exp 226, post hoc: D173 - B (all d) against the steady long-range part (primelab.windowvar.steady) at the six counted
heights (exps 220, 222, 223, and 226's registered 6e6), pooled with plain means (se from the scatter over heights).
Usage: python3 post226.py -> post226_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
from primelab.windowvar import steady
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
SRC = {500000: '../exp220_gap_groups/run220_500000.npz', 1000000: '../exp220_gap_groups/run220_1000000.npz',
       2000000: '../exp220_gap_groups/run220_2000000.npz', 3000000: '../exp223_near_pairs/run223_3000000.npz',
       4000000: '../exp222_pair_predict/run222_4000000.npz', 6000000: 'run226_6000000.npz'}
out = [provenance_line(), 'N1 region | D173 | B | D173 - B | steady | D173 - B - steady']
rows = {'TOTAL': [], 'UP': []}
for N1, f in SRC.items():
    r = np.load(os.path.join(HERE, f)); a = r['acc']
    if a.ndim == 5: a = a.sum(0)
    a = a.sum(0); dg = float(r['diagb'].sum())
    for k, s, w in (('TOTAL', slice(None), (0.5, 1.0)), ('UP', slice(6, None), (0.5, 0.7))):
        aa = a[s].sum(0)
        m4, q, m173 = (aa[:, 0], aa[:, 1], aa[:, 2]) if aa.shape[-1] == 3 else (aa[:, I['M4N']], aa[:, I['Q']], aa[:, I['M173']])
        D = 2 * (m173 - q).sum() / dg; B = 2 * (m173 - m4).sum() / dg; fs, _ = steady(N1, N1 + N1 // 10, *w, gam=gam)
        rows[k].append((D - B, fs)); out.append(f'  {N1:>8d} {k:5s} | {D:+.4f} | {B:+.4f} | {D - B:+.4f} | {fs:+.4f} | {D - B - fs:+.4f}')
for k, v in rows.items():
    v = np.array(v); n = len(v); m = v.mean(0); se = v[:, 0].std(ddof=1) / np.sqrt(n); r2 = (v[:, 0] - v[:, 1])
    out.append(f'  {k}: mean D173 - B {m[0]:+.4f} +- {se:.4f} (vs 0: {m[0] / se:+.1f} se); mean steady {m[1]:+.4f}; '
               f'mean D173 - B - steady {r2.mean():+.4f} +- {r2.std(ddof=1) / np.sqrt(n):.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'post226_out.txt'), 'w').write(txt + '\n')
