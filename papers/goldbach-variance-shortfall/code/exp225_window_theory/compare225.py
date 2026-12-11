"""Exp 225: the closed form for D4's steady far-window part,
   far_steady(N) = 2 [log(2/pi) - gamma - e(N)] / (ln^2 N - 2 ln N + 2 - pi^2/6),  N = band middle,
with e(N) = band mean of E_N^2/(N/2) from zeta zeros, against (i) pred225's per-slice evaluation, (ii) exp 223's exact far term
(terms223_*.npz, read-only) and (iii) the measured shortfall D173 and B (exps 220, 222, 223 counts, read-only), TOTAL, all d.
Usage: python3 compare225.py -> compare225_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, diag, I
from zeros225 import E_zeros
VC = math.log(2 / math.pi) - 0.5772156649015329; C0 = 2 - math.pi ** 2 / 6
def e_band(N1, n=400):
    Ns = np.linspace(N1, N1 * 1.1, n); return float(np.mean([E_zeros(N) ** 2 / (N / 2) for N in Ns]))
def steady(N1, e=None):
    L = math.log(1.05 * N1); e = e_band(N1) if e is None else e
    return 2 * (VC - e) / (L * L - 2 * L + C0), e
X = '../exp223_near_pairs'
SRC = {500000: '../exp220_gap_groups/run220_500000.npz', 1000000: '../exp220_gap_groups/run220_1000000.npz',
       2000000: '../exp220_gap_groups/run220_2000000.npz', 3000000: f'{X}/run223_3000000.npz', 4000000: '../exp222_pair_predict/run222_4000000.npz'}
out = [provenance_line(), f'log(2/pi) - gamma = {VC:.4f}; 2 - pi^2/6 = {C0:.4f}',
       'N1 | e(N) zeros | far_steady | far exact (exp 223) | exact - steady | B | B + far_steady | D173 measured | measured - (B + far_steady)']
rs = []
for N1, f in SRC.items():
    r = np.load(os.path.join(HERE, f)); a = r['acc']
    if a.ndim == 5: a = a.sum(0)
    a = a.sum(0).sum(0)                                                # bins x stats
    m4, q, m173 = (a[:, 0], a[:, 1], a[:, 2]) if a.shape[-1] == 3 else (a[:, I['M4N']], a[:, I['Q']], a[:, I['M173']])
    dg = float(r['diagb'].sum()); B = 2 * (m173 - m4).sum() / dg; D173 = 2 * (m173 - q).sum() / dg
    t = np.load(os.path.join(HERE, X, f'terms223_{N1}.npz')); fx = -2 * t['far_TOTAL'].sum() / dg
    fs, e = steady(N1); rs.append((fx - fs, D173 - B - fs))
    out.append(f'  {N1:>8d} | {e:.3f} | {fs:+.4f} | {fx:+.4f} | {fx - fs:+.4f} | {B:+.4f} | {B + fs:+.4f} | {D173:+.4f} | {D173 - B - fs:+.4f}')
d = np.array(rs)
out.append(f'  mean over 5 heights: exact far - steady {d[:, 0].mean():+.4f} (sd {d[:, 0].std(ddof=1):.4f}); measured D173 - (B + steady) {d[:, 1].mean():+.4f} (sd {d[:, 1].std(ddof=1):.4f})')
out.append('Forecast (no counting): far_steady with e from zeros, and its long-run mean (e = 0.1875):')
for N1 in (10 ** 7, 3 * 10 ** 7, 10 ** 8, 10 ** 9, 10 ** 12):
    fs, e = steady(N1) if N1 <= 10 ** 9 else (None, None)
    fm, _ = steady(N1, 0.1875)
    out.append(f'  N1 = {N1:.0e}: far_steady ' + (f'{fs:+.4f} (e = {e:.3f})' if fs is not None else 'n/a') + f'; long-run mean {fm:+.4f}')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'compare225_out.txt'), 'w').write(txt + '\n')
