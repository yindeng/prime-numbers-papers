"""Exp 190 runs. Usage: python3 run190.py TAG H0 NK CONFIGS(comma, kind:step:nl:mode; mode 'split' = split190.split by labels,
'one' = primelab.offsets.one with offsets step * label, e.g. sum:0:2:split,sum:2:1001:one). n = H0 + k (step 1), k < NK.
-> run190_TAG.npz, per-n rows (W_meas, Bt_meas, W_model, Bt_model, diag); for mode 'one' W = the whole E^2 and Bt = 0.
Not committed; grade190.py packs 400 blocks."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup
from primelab.offsets import one
from split190 import labels190, split

if __name__ == '__main__':
    tag, H0, NK = sys.argv[1], int(float(sys.argv[2])), int(sys.argv[3])
    confs = [c.split(':') for c in sys.argv[4].split(',')]
    prov = provenance_line(); print(prov, flush=True); t0 = time.time()
    Ntop = H0 + NK; st = Setup(Ntop + 3000)
    res = {'provenance': prov, 'n0': np.arange(H0, H0 + NK)}
    for kind, step, nl, mode in confs:
        step, nl = int(step), int(nl); lab = labels190(step, nl, Ntop // 2 + 2); key = f'{kind}_{step}_{nl}'
        if mode == 'split':
            R = np.array([split(st, lab, step, nl, kind, n) for n in range(H0, H0 + NK)])
        else:
            carr = step * lab
            R = np.array([(r[0], 0.0, r[1], 0.0, r[2]) for r in (one(st, carr, kind, n) for n in range(H0, H0 + NK))])
        res[key] = R
        Wd, Btd, Wm, Btm, dg = R.sum(0)
        print(f'{key:14s} D {(Wm + Btm - Wd - Btd) / dg:+.4f}  D_W {(Wm - Wd) / dg:+.4f}  D_Bt {(Btm - Btd) / dg:+.4f}'
              f'  ({time.time() - t0:.0f} s)', flush=True)
        np.savez(os.path.join(HERE, f'run190_{tag}.npz'), **res)
