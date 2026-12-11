"""Exp 219: all-gap z-centred count over a NARROW band N in [N1, 1.1 N1) with fine d bins in fractions of N1
(primelab.pcblocks with dedges). Usage: python3 run219.py N1 Z NPROC -> run219_{N1}.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pcblocks import all_gaps_blocks
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55])
N1, z, nproc = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]); N2 = N1 + N1 // 10
de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
prov = provenance_line(); t0 = time.time(); acc, dg, db = all_gaps_blocks(N1, N2, z, nproc, dedges=de)
np.savez(os.path.join(HERE, f'run219_{N1}.npz'), provenance=prov, acc=acc, diag=dg, diagb=db, N1=N1, N2=N2, z=z, dedges=de, fr=FR)
print(prov, f'N1={N1} done in {time.time() - t0:.0f} s')
