"""Exp 190 checks: the split model summed over labels equals primelab.offsets.one (exp 188's model) and the split data sum to its
measured E^2, for random labels without offsets (Z split) and for offset classes (sums and differences). Writes check190_out.txt."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup
from primelab.offsets import one
from split190 import labels190, split
out = [provenance_line()]
st = Setup(420000); Ltop = 200000; worst = 0.0
for step, nl in ((0, 2), (6, 2), (30, 3), (210, 2)):
    lab = labels190(step, nl, Ltop); carr = step * lab
    for kind in ('sum', 'diff'):
        for n in (250003, 250010, 333337):
            Wd, Btd, Wm, Btm, dg = split(st, lab, step, nl, kind, n)
            e2, model, diag, sp, parts = one(st, carr, kind, n)
            worst = max(worst, abs(Wm + Btm - model) / diag, abs(Wd + Btd - e2) / diag, abs(dg / diag - 1))
            out.append(f'step {step:3d} nl {nl} {kind:4s} n {n}: W/diag model {Wm / dg:+9.3f} data {Wd / dg:+9.3f};'
                       f'  Bt/diag model {Btm / dg:+9.3f} data {Btd / dg:+9.3f}')
out.append(f'max |split total - offsets.one| / diag (model and data), and diag: {worst:.1e}')
open(os.path.join(HERE, 'check190_out.txt'), 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
