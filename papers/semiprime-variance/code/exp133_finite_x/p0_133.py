"""Exp 133, P0 substitute: the rule (m, D from Selberg–Delange) at large x against V*(theta = 0.2).
P0 as registered (x = 1e60) needs q up to 20 x^theta ~ 2e13 and is not computable here; this runs x = 1e20 ... 1e30
(Y = x^0.2) and fits the gap V* - V_pred = a/L + b/L^2."""
import sys
import numpy as np
sys.path.insert(0, '../../lib')
from primelab import provenance_line
from primelab.zmeasure import Vstar
from run133 import lam_cache, line_sum, sd_density

print(provenance_line(), flush=True)
lam = lam_cache()
th = 0.2
for z, exps in ((0.5, (20, 25, 30)), (0.5 + 0.5j, (20, 25, 30)), (1j, (20, 25))):
    a2 = round(abs(z) ** 2, 12)
    Vs = float(Vstar(z, complex(z).conjugate(), th).real)
    rows = []
    for e in exps:
        L = e * np.log(10); Y = round(10 ** (e * th))
        g = abs(sd_density(lam[str(z)], z, L)) ** 2 / sd_density(lam[str(1.0 if a2 == 1 else a2)], a2, L).real
        out = []
        for beta in (False, True):
            S = line_sum(complex(z), lam[str(z)], L, Y, beta)
            out.append(1 - g * (1 + 2 * S[20 * Y] - S[10 * Y]))
        rows.append((L, *out))
        print(f'z={z} x=1e{e} Y={Y}: V_pred={out[0]:.5f}  V_pred(beta)={out[1]:.5f}  V*={Vs:.5f}  gaps {Vs - out[0]:.5f} {Vs - out[1]:.5f}', flush=True)
    if len(rows) >= 3:
        for k, name in ((1, 'registered'), (2, 'beta')):
            Ls = np.array([r[0] for r in rows]); gap = Vs - np.array([r[k] for r in rows])
            a, b = np.linalg.lstsq(np.vstack([1 / Ls, 1 / Ls ** 2]).T, gap, rcond=None)[0]
            L60 = 60 * np.log(10)
            print(f'   {name}: gap = {a:.4f}/L + {b:.3f}/L^2  ->  gap at x = 1e60: {a / L60 + b / L60 ** 2:.5f}', flush=True)
