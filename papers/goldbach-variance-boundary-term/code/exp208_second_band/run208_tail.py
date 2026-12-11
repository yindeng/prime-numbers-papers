"""Exp 208 supplement (review): the registered run's d-bins end at 1e6, but in N in [2e6, 4e6) the direct link d
reaches N/2 < 2e6. This run sums the missing gaps g = d in (1e6, N2/2] (mode 0, z = 13, same bands, 20 N blocks) into one
extra d-bin (1e6, 2e6], with every gap and the fully random pass on none. These pairs all have p < 0.3N (d < 0.2N in UP),
so only LOW and TOTAL change. Resumable like run208.py. Usage: python3 run208_tail.py NPROC -> run208_tail.npz"""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, BANDS, NSTAT
N1, N2, Z, NBLK, CH = 2000000, 4000000, 13, 20, 64
EDGES = np.array([10 ** 6, N2 // 2], np.int64)
T = None
def work(gs):
    return sum(T.run(int(g), 0, N1, N2, dedges=EDGES, nblk=NBLK) for g in gs)
if __name__ == '__main__':
    prov = provenance_line(); print(prov, flush=True); t0 = time.time()
    T = Tables(N2, Z)
    gs = np.arange(10 ** 6 + 2, N2 // 2 + 1, 2)
    chunks = [gs[i:i + CH] for i in range(0, len(gs), CH)]
    out = os.path.join(HERE, 'run208_tail.npz'); acc = np.zeros((NBLK, len(BANDS) - 1, 1, NSTAT)); start = 0; resumes = []
    if os.path.exists(out):
        c = np.load(out)
        if int(c['done']) < len(chunks): acc, start = c['acc'].copy(), int(c['done']); resumes = list(c['resumes']) + [f'{start}: {prov}']; prov = str(c['provenance'])
    print(f'{len(gs)} gaps in {len(chunks)} chunks; start {start}', flush=True)
    with Pool(int(sys.argv[1])) as pool:
        for ci, r in enumerate(pool.imap(work, chunks[start:]), start):
            acc += r
            if (ci + 1) % 50 == 0 or ci + 1 == len(chunks):
                np.savez(out + '.tmp.npz', provenance=prov, resumes=np.array(resumes, dtype=str), acc=acc, dedges=EDGES,
                         done=ci + 1, nchunks=len(chunks), N1=N1, N2=N2, z=Z)
                os.replace(out + '.tmp.npz', out)
                print(f'{ci + 1}/{len(chunks)} chunks ({time.time() - t0:.0f} s)', flush=True)
