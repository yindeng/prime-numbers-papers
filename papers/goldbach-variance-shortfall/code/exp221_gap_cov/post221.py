"""Exp 221, post hoc: per bin, the measured D173 = 2 (M173 - Q) / diag minus its far-window prediction (near pair at its
HL mean), against exp 207's B = 2 (M173 - M4N) / diag. If the difference tracks B, the near-far connected part is what
HL's 4-point law predicts and D4 = D173 - B is the far window's weighted pair-correlation error alone. -> post221_out.txt"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
out = [provenance_line(), 'bin:            ' + '  '.join(f'{b:>15d}' for b in range(9)), '(measured D173 - far-window prediction) | B']
for N1 in (500000, 1000000, 2000000):
    t = np.load(os.path.join(HERE, f't1_221_{N1}.npz')); r = np.load(os.path.join(HERE, f'../exp220_gap_groups/run220_{N1}.npz'))
    dg = float(t['diag']); a = r['acc'].sum((0, 1, 2))                   # bins x (M4N, Q, M173)
    D173 = -2 * t['QM173'] / dg; Dfar = -2 * t['pred'].sum(0) / dg; B = 2 * (a[:, 2] - a[:, 0]) / dg
    out.append(f'N1 = {N1:.0e}: ' + '  '.join(f'{x:+.4f}|{b:.4f}' for x, b in zip(D173 - Dfar, B)))
    out.append(f'   D4 (measured) vs far-window D173 prediction alone: ' + '  '.join(f'{x:+.4f}|{y:+.4f}' for x, y in zip(D173 - B, Dfar)))
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'post221_out.txt'), 'w').write(txt + '\n')
