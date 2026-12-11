"""Exp 222: the full z-centred 4-point count over N in [N1, 1.1 N1) with exp 219's d bins (primelab.pcblocks, 20 N blocks),
to test pair222's registered prediction. Checkpointed by 16 gap chunks (gap_subset_blocks; sum = all_gaps_blocks) after a
container restart killed the first attempt. Usage: python3 run222.py N1 NPROC -> run222_{N1}.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pcblocks import gap_subset_blocks
from primelab.paracount import Tables, diag
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); NCH = 16; NBLK = 20
N1, nproc = int(float(sys.argv[1])), int(sys.argv[2]); N2 = N1 + N1 // 10
de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
prov = provenance_line(); t0 = time.time(); ck = os.path.join(HERE, f'run222_{N1}_ckpt.npz')
gs = np.arange(2, N2 // 2 + 1, 2); T = Tables(N2, 13)
if os.path.exists(ck):
    c = np.load(ck); acc, done = c['acc'], list(c['done']); assert str(c['provenance']) == prov, 'checkpoint from another commit'
else: acc, done = None, []
for k in range(NCH):
    if k in done: continue
    a = gap_subset_blocks(N1, N2, 13, nproc, gs[k::NCH], nblk=NBLK, dedges=de, T=T)
    acc = a if acc is None else acc + a; done.append(k)
    np.savez(ck, acc=acc, done=np.array(done), provenance=prov); print(f'chunk {k} done at {time.time() - t0:.0f} s', flush=True)
dg = diag(T, N1, N2); W = (N2 - N1) // NBLK
db = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < NBLK - 1 else N2) for b in range(NBLK)])
np.savez(os.path.join(HERE, f'run222_{N1}.npz'), provenance=prov, acc=acc, diag=dg, diagb=db, N1=N1, N2=N2, z=13, dedges=de, fr=FR)
os.remove(ck); print(prov, f'N1={N1} done in {time.time() - t0:.0f} s (this session)')
