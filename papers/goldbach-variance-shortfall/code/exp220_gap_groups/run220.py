"""Exp 220: exp 219's narrow-band, fine-d all-gap count, split two ways: every gap in one of G = 40 random groups
(primelab.bsample.sample_gaps with gfrac = 1, seed 220) and N in 20 contiguous blocks.
Keeps M4N, Q, M173 per (gap group, N block, band, d bin). Usage: python3 run220.py N1 Z NPROC [tag] -> run220_{tag or N1}.npz"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, BANDS, I, diag
from primelab.bsample import sample_gaps
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); G, NBLK, SEED = 40, 20, 220
KEEP = [I['M4N'], I['Q'], I['M173']]
_T = None; _A = None
def work(job):
    gs, gr = job; N1, N2, de = _A
    out = np.zeros((G, NBLK, len(BANDS) - 1, len(de) - 1, len(KEEP)))
    for g, k in zip(gs, gr): out[k] += _T.run(int(g), 0, N1, N2, dedges=de, nblk=NBLK)[..., KEEP]
    return out
if __name__ == '__main__':
    N1, z, nproc = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]); N2 = N1 + N1 // 10
    tag = sys.argv[4] if len(sys.argv) > 4 else str(N1)
    de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
    gs, gr, ng = sample_gaps(N2, 1.0, SEED, G); assert len(gs) == ng
    prov = provenance_line(); t0 = time.time()
    _T = Tables(N2, z); _A = (N1, N2, de)
    jobs = [(gs[i::64], gr[i::64]) for i in range(64)]
    with Pool(nproc) as pool: acc = sum(pool.map(work, jobs))
    W = (N2 - N1) // NBLK
    db = np.array([diag(_T, N1 + b * W, N1 + (b + 1) * W if b < NBLK - 1 else N2) for b in range(NBLK)])
    np.savez_compressed(os.path.join(HERE, f'run220_{tag}.npz'), provenance=prov, acc=acc, keep=np.array(['M4N', 'Q', 'M173']),
                        diagb=db, N1=N1, N2=N2, z=z, dedges=de, fr=FR, G=G, seed=SEED)
    print(prov, f'N1={N1} done in {time.time() - t0:.0f} s')
