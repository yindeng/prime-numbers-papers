"""Exp 226: the full z-centred 4-point count over N in [N1, 1.1 N1) (exp 219's d bins, 20 N blocks), checkpointed
(primelab.pcblocks.checkpointed_blocks). Usage: python3 run226.py N1 NPROC -> run226_{N1}.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pcblocks import checkpointed_blocks
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55])
N1, nproc = int(float(sys.argv[1])), int(sys.argv[2]); N2 = N1 + N1 // 10
de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
prov = provenance_line(); t0 = time.time()
acc, dg, db = checkpointed_blocks(N1, N2, 13, nproc, os.path.join(HERE, f'run226_{N1}_ckpt.npz'), prov, nblk=20, dedges=de,
                                  log=lambda s: print(f'{s} at {time.time() - t0:.0f} s', flush=True))
np.savez(os.path.join(HERE, f'run226_{N1}.npz'), provenance=prov, acc=acc, diag=dg, diagb=db, N1=N1, N2=N2, z=13, dedges=de, fr=FR)
print(prov, f'N1={N1} done in {time.time() - t0:.0f} s (this session)')
