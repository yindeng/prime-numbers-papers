"""Exp 226, exploration on the five measured heights: closed-form steady far part for TOTAL (window (N/2, N)) and UP
(window (N/2, 0.7N]: far pairs of p >= 0.3N) against exp 223's exact far terms and the measured shortfall D173 and B.
Reads data files of exps 193, 220, 222, 223 (read-only). Usage: python3 explore226.py -> explore226_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import I
from primelab.windowvar import steady, exact_hl_piece, vhl_closed
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
X = '../exp223_near_pairs'
SRC = {500000: '../exp220_gap_groups/run220_500000.npz', 1000000: '../exp220_gap_groups/run220_1000000.npz',
       2000000: '../exp220_gap_groups/run220_2000000.npz', 3000000: f'{X}/run223_3000000.npz', 4000000: '../exp222_pair_predict/run222_4000000.npz'}
REG = {'TOTAL': (slice(None), (0.5, 1.0)), 'UP': (slice(6, None), (0.5, 0.7))}
out = [provenance_line(), f'V_HL/H closed: TOTAL {vhl_closed(0.5, 1.0):.4f}, UP {vhl_closed(0.5, 0.7):.4f}',
       'N1 region | e | steady | exact HL piece vs closed (e=0) | far exact | B | D173 | D173 - B - steady | near (exp 223)']
res = {k: [] for k in REG}
for N1, f in SRC.items():
    N2 = N1 + N1 // 10; r = np.load(os.path.join(HERE, f)); a = r['acc']
    if a.ndim == 5: a = a.sum(0)
    a = a.sum(0)                                              # band x bin x stat
    dg = float(r['diagb'].sum()); t = np.load(os.path.join(HERE, X, f'terms223_{N1}.npz'))
    for k, (s, (wa, wb)) in REG.items():
        aa = a[s].sum(0)
        m4, q, m173 = (aa[:, 0], aa[:, 1], aa[:, 2]) if aa.shape[-1] == 3 else (aa[:, I['M4N']], aa[:, I['Q']], aa[:, I['M173']])
        B = 2 * (m173 - m4).sum() / dg; D173 = 2 * (m173 - q).sum() / dg
        fx = -2 * t[f'far_{k}'].sum() / dg; nr = -2 * t[f'near_{k}'].sum() / dg
        fs, e = steady(N1, N2, wa, wb, gam=gam)
        hx, sb = exact_hl_piece(N1, N2, wa, wb, S=50); hc, _ = steady(N1, N2, wa, wb, e=0.0, Sbar=sb)
        res[k].append((D173 - B - fs, fx - fs, nr))
        out.append(f'  {N1:>8d} {k:5s} | {e:.3f} | {fs:+.4f} | {hx:+.4f} vs {hc:+.4f} | {fx:+.4f} | {B:+.4f} | {D173:+.4f} | {D173 - B - fs:+.4f} | {nr:+.4f}')
for k in REG:
    d = np.array(res[k])
    out.append(f'  {k}: D173 - B - steady mean {d[:, 0].mean():+.4f} sd {d[:, 0].std(ddof=1):.4f}; far exact - steady mean {d[:, 1].mean():+.4f} sd {d[:, 1].std(ddof=1):.4f}; near mean {d[:, 2].mean():+.4f} sd {d[:, 2].std(ddof=1):.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'explore226_out.txt'), 'w').write(txt + '\n')
