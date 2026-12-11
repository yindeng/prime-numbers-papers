"""Exp 227: the far- and near-window 2-point parts of Q - M173 per N block (primelab.pairterms.block_terms, exp 223's
terms223 moved to lib), same 20 blocks as run227, regions TOTAL (0, .5) and UP (.3, .5), exp 219's d bins.
Usage: python3 terms227.py N1 [S_per_block=10] -> terms227_{N1}.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pairterms import block_terms
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13; NBLK = 20
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
N1 = int(float(sys.argv[1])); S = int(sys.argv[2]) if len(sys.argv) > 2 else 10
N2 = N1 + N1 // 10; t0 = time.time(); prov = provenance_line()
de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
res = block_terms(N1, N2, Z, REG, de, nblk=NBLK, S=S)
np.savez(os.path.join(HERE, f'terms227_{N1}.npz'), provenance=prov, N1=N1, N2=N2, S=S, dedges=de, **res)
print(prov, f'N1={N1} S={S}/block done in {time.time() - t0:.0f} s; even N per block {res["nN_block"].min()}-{res["nN_block"].max()}', flush=True)
