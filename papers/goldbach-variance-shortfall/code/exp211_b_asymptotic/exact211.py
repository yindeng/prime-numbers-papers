"""Exp 211: exact exp 207 B over every even N in [N1, N2) and EVERY gap (gfrac 1; near pair = actual primes), via
primelab.bsample (the code of exps 209-210). Usage: python3 exact211.py TAG N1 N2 Z NPROC -> exact211_TAG.npz, log to stdout."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, BANDS, I, diag
from primelab.bsample import sample_gaps, run_sample, DEDGES
tag, N1, N2, z, nproc = sys.argv[1], int(float(sys.argv[2])), int(float(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5])
prov = provenance_line(); print(prov, flush=True); t0 = time.time()
gs, gr, ngall = sample_gaps(N2, 1.0, 2110)
T = Tables(N2, z); dg = diag(T, N1, N2); out = os.path.join(HERE, f'exact211_{tag}.npz')
up = np.zeros((len(BANDS) - 1, len(DEDGES) - 1), bool); up[6:] = True
def ckpt(acc, done, nch, ngd):
    np.savez(out, provenance=prov, acc=acc, diag=dg, N1=N1, N2=N2, z=z, gfrac=1.0, seed=2110, full=0, bands=BANDS,
             dedges=DEDGES, done=done, nchunks=nch, ngaps_done=ngd, ngaps=len(gs))
    print(f'  {done}/{nch} chunks  partial B total {2 * (acc[..., I["M173"]].sum() - acc[..., I["M4N"]].sum()) / dg:+.6f}  {time.time() - t0:.0f} s', flush=True)
run_sample(T, N1, N2, gs, gr, nproc, on_checkpoint=ckpt)
