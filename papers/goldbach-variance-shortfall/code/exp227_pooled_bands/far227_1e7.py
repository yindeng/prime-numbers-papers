"""Exp 227: exp 225's registered P1 (pred225.txt): the exact far term (TOTAL, all d, D4 units) over N in [1e7, 1.1e7)
against the closed form far_steady with e(N) from 3000 zeros; interval registered there: [-0.0254, +0.0010].
Usage: python3 far227_1e7.py [S_per_block=5] -> far227_1e7_out.txt, far227_1e7.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pairterms import block_terms
from primelab.paracount import Tables, diag
from primelab.windowvar import steady
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13; NBLK = 20
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
S = int(sys.argv[1]) if len(sys.argv) > 1 else 5
N1 = 10 ** 7; N2 = N1 + N1 // 10; t0 = time.time(); prov = provenance_line()
de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
res = block_terms(N1, N2, Z, REG, de, nblk=NBLK, S=S); t1 = time.time() - t0
T = Tables(N2, Z); W = (N2 - N1) // NBLK
db = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < NBLK - 1 else N2) for b in range(NBLK)]); dg = db.sum()
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
out = [prov, f'N in [{N1}, {N2}), S={S}/block, {len(gam)} zeros; terms in {t1:.0f} s, diag {dg:.6g}']
for k, (a, b) in (('TOTAL', (0.5, 1.0)), ('UP', (0.5, 0.7))):
    far = -2 * res[f'far_{k}'].sum() / dg; near = -2 * res[f'near_{k}'].sum() / dg; fs, e = steady(N1, N2, a, b, gam=gam)
    out.append(f'  {k:5s}: exact far {far:+.4f}, near {near:+.4f}; steady closed form {fs:+.4f} (e = {e:.3f}); far - steady {far - fs:+.4f}')
    if k == 'TOTAL': out.append(f'  exp 225 P1: far in [-0.0254, +0.0010] -> ' + ('PASS' if -0.0254 <= far <= 0.0010 else 'FAIL'))
np.savez(os.path.join(HERE, 'far227_1e7.npz'), provenance=prov, N1=N1, N2=N2, S=S, dedges=de, diagb=db, **res)
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'far227_1e7_out.txt'), 'w').write(txt + '\n')
