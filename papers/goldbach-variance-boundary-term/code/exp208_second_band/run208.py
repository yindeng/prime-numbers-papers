"""Exp 208 runs (exp 207's run207.py with the instrument from primelab.paracount). Usage: python3 run208.py TAG N1 N2 Z MODE GFRAC FULLFRAC SEED NPROC [NBLK=20]
Every even N in [N1, N2). Outer gaps g (even; mode 0: g = d, 2 <= g < N2/2; mode 1: g = e, 4 <= g < N2): each g is
kept with probability GFRAC (1 = all), and gets the fully random pass (all odd x) with probability FULLFRAC; each kept g
is placed in random order (default_rng(SEED)). para207.c's cell statistics (10 bands of p/N x 12 d-bins
x 13 stats) are summed over g per contiguous block of N (NBLK blocks): all kept g -> 'acc'[blk]; fully random-pass g ->
'accs'[blk]. The centred sums need every g (their per-g terms carry first-order pair-count errors that cancel
only in the sum over all g), so errors come from the N blocks.
Also the z-centred diagonal over the band. -> run208_TAG.npz (small; committed)."""
import os, sys, time
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, BANDS, DEDGES, NSTAT, diag

NG = 50
T = None
def work(args):
    gs, mode, N1, N2, fulls, nblk = args
    nb, nd = len(BANDS) - 1, len(DEDGES) - 1
    res = np.zeros((len(gs), nblk, nb, nd, NSTAT))
    for i, (g, f) in enumerate(zip(gs, fulls)):
        res[i] = T.run(int(g), mode, N1, N2, full=bool(f), nblk=nblk).reshape(nblk, nb, nd, NSTAT)
    return res

if __name__ == '__main__':
    tag = sys.argv[1]; N1, N2 = int(float(sys.argv[2])), int(float(sys.argv[3])); z = int(sys.argv[4]); mode = int(sys.argv[5])
    gfrac, ffrac, seed, nproc = float(sys.argv[6]), float(sys.argv[7]), int(sys.argv[8]), int(sys.argv[9])
    nblk = int(sys.argv[10]) if len(sys.argv) > 10 else 20
    prov = provenance_line(); print(prov, flush=True); t0 = time.time()
    T = Tables(N2, z)
    print(f'tables {time.time() - t0:.0f} s', flush=True)
    gall = np.arange(2, N2 // 2 + 1, 2) if mode == 0 else np.arange(4, N2, 2)
    rng = np.random.default_rng(seed)
    keep = rng.random(len(gall)) < gfrac
    full = rng.random(len(gall)) < ffrac
    grp = rng.integers(0, NG, len(gall))
    gs, fs, gr = gall[keep], full[keep], grp[keep]
    order = rng.permutation(len(gs))                       # balance the work between processes
    gs, fs, gr = gs[order], fs[order], gr[order]
    nb, nd = len(BANDS) - 1, len(DEDGES) - 1
    acc = np.zeros((nblk, nb, nd, NSTAT)); accs = np.zeros((nblk, nb, nd, NSTAT))
    CH = 64
    chunks = [(gs[i:i + CH], mode, N1, N2, fs[i:i + CH], nblk) for i in range(0, len(gs), CH)]
    W = (N2 - N1) // nblk
    dgb = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < nblk - 1 else N2) for b in range(nblk)]); dg = dgb.sum()
    print(f'{len(gs)} gaps ({fs.sum()} with the fully random pass); diag {dg:.6e}', flush=True)
    # Resume (added after registration, because container restarts killed the run): the chunk order is fixed by SEED and
    # the checkpoint holds the sums after exactly `done` chunks, so continuing from it adds the same terms in the same order.
    out = os.path.join(HERE, f'run208_{tag}.npz'); start = 0; resumes = []
    if os.path.exists(out):
        c = np.load(out)
        same = all(float(c[k]) == float(v) for k, v in (('N1', N1), ('N2', N2), ('z', z), ('mode', mode), ('gfrac', gfrac),
                                                         ('ffrac', ffrac), ('seed', seed), ('nblk', nblk), ('nchunks', len(chunks))))
        if same and int(c['done']) < len(chunks):
            acc, accs, start = c['acc'].copy(), c['accs'].copy(), int(c['done'])
            resumes = list(c['resumes']) if 'resumes' in c.files else []
            resumes.append(f'{start}: {prov}'); prov = str(c['provenance'])
            print(f'resuming after chunk {start} (first run: {prov})', flush=True)
    with Pool(nproc) as pool:
        for ci, res in enumerate(pool.imap(work, chunks[start:]), start):
            i0 = ci * CH
            for k in range(res.shape[0]):
                acc += res[k]
                if fs[i0 + k]: accs += res[k]
            if (ci + 1) % 50 == 0 or ci + 1 == len(chunks):
                np.savez(out + '.tmp.npz', provenance=prov, resumes=np.array(resumes, dtype=str), acc=acc, accs=accs, diag=dg, diagb=dgb, nblk=nblk,
                         N1=N1, N2=N2, z=z, mode=mode, gfrac=gfrac, ffrac=ffrac, seed=seed, bands=BANDS, dedges=DEDGES,
                         done=ci + 1, nchunks=len(chunks))
                os.replace(out + '.tmp.npz', out)
                Q = acc[..., 0].sum(); M = acc[..., 1].sum(); M4 = acc[..., 2].sum()
                print(f'{ci + 1}/{len(chunks)} chunks  D173 {2 * (M - Q) / dg:+.5f}  D4 {2 * (M4 - Q) / dg:+.5f} '
                      f'(partial)  {time.time() - t0:.0f} s', flush=True)
