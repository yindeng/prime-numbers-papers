"""Exp 227: the exact far and near terms (TOTAL and UP, all d) at narrow bands [N1, 1.02 N1) of independent far windows
above 1e7, one slice per block (20 blocks), against the closed form (primelab.windowvar.steady) with e(N) from 3000
zeros. No 4-point count is possible there; this measures the lag-level excursion far - steady at independent windows.
Usage: python3 farhigh227.py N1 [N1 ...] -> farhigh227_out.txt (appended), farhigh227_{N1}.npz"""
import os, sys, time, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pairterms import block_terms
from primelab.paracount import Tables, diag
from primelab.windowvar import steady
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13; NBLK = 20
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
for N1 in [int(float(a)) for a in sys.argv[1:]]:
    N2 = N1 + N1 // 50; t0 = time.time(); prov = provenance_line()
    de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
    res = block_terms(N1, N2, Z, REG, de, nblk=NBLK, S=1); t1 = time.time() - t0
    T = Tables(N2, Z); W = (N2 - N1) // NBLK
    db = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < NBLK - 1 else N2) for b in range(NBLK)]); dg = db.sum(); del T
    out = [f'{prov}  N in [{N1}, {N2}), S=1/block; terms in {t1:.0f} s, total {time.time() - t0:.0f} s']
    for k, (a, b) in (('TOTAL', (0.5, 1.0)), ('UP', (0.5, 0.7))):
        far = -2 * res[f'far_{k}'].sum() / dg; near = -2 * res[f'near_{k}'].sum() / dg; fs, e = steady(N1, N2, a, b, gam=gam)
        fb = -2 * res[f'far_{k}'].sum(1) / db
        out.append(f'  {k:5s}: exact far {far:+.4f} (blocks sd {fb.std(ddof=1):.4f}), near {near:+.4f}; steady {fs:+.4f} (e = {e:.3f}); far - steady {far - fs:+.4f}')
    np.savez(os.path.join(HERE, f'farhigh227_{N1}.npz'), provenance=prov, N1=N1, N2=N2, S=1, dedges=de, diagb=db, **res)
    txt = '\n'.join(out); print(txt, flush=True); open(os.path.join(HERE, 'farhigh227_out.txt'), 'a').write(txt + '\n')
