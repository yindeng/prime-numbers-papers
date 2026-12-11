"""Origin: moved from exp215_zcent_low/run215.py (exp 216); the worker and accumulation loop unchanged, wrapped as
a function; the command-line block and file writing stay in the experiments.
Exp 207's centred parallelogram count (primelab.paracount, Goldbach reading, z-centring) over every even N in [N1, N2) and
every gap, summed into nblk contiguous N blocks (errors: jackknife over N blocks, as exp 207)."""
import numpy as np
from multiprocessing import Pool
from .paracount import Tables, BANDS, diag
from .bsample import DEDGES
_T = None; _A = None
def _work(gs):
    N1, N2, nblk, de = _A; out = np.zeros((nblk, len(BANDS) - 1, len(de) - 1, 13))
    for g in gs: out += _T.run(int(g), 0, N1, N2, dedges=de, nblk=nblk)
    return out
def all_gaps_blocks(N1, N2, z, nproc, nblk=20, dedges=None):
    """-> (acc[nblk, bands, d bins, NSTAT], diag over [N1, N2), per-block diag). Uses fork; builds Tables(N2, z).
    dedges (new in exp 218, optional): d bin edges (int array; last edge >= N2 // 2); default bsample.DEDGES as before."""
    global _T, _A
    de = np.ascontiguousarray(DEDGES if dedges is None else dedges, np.int64)
    _T = Tables(N2, z); _A = (N1, N2, nblk, de); dg = diag(_T, N1, N2)
    gs = np.arange(2, N2 // 2 + 1, 2); chunks = [gs[i::64] for i in range(64)]
    with Pool(nproc) as pool: acc = sum(pool.map(_work, chunks))
    W = (N2 - N1) // nblk
    db = np.array([diag(_T, N1 + b * W, N1 + (b + 1) * W if b < nblk - 1 else N2) for b in range(nblk)])
    return acc, dg, db

def gap_subset_blocks(N1, N2, z, nproc, gs, nblk=20, dedges=None, T=None):
    """New in exp 222: the same count as all_gaps_blocks restricted to the even gaps gs (so long runs can be checkpointed
    by gap chunks; summing over a partition of all even gaps 2..N2//2 gives all_gaps_blocks' acc). Returns acc only.
    T: an existing Tables(N2, z) to reuse (built if None)."""
    global _T, _A
    de = np.ascontiguousarray(DEDGES if dedges is None else dedges, np.int64)
    _T = Tables(N2, z) if T is None else T; _A = (N1, N2, nblk, de)
    gs = np.asarray(gs, np.int64); chunks = [gs[i::64] for i in range(64)]
    with Pool(nproc) as pool: return sum(pool.map(_work, chunks))

def checkpointed_blocks(N1, N2, z, nproc, ckpt, provenance, nchunk=16, nblk=20, dedges=None, log=print):
    """New in exp 226 (the loop of exp 222's run222.py / exp 223's run223.py, moved here instead of a third copy):
    all_gaps_blocks' count over nchunk interleaved gap chunks, saving acc after each chunk to the .npz path ckpt and
    resuming from it (the checkpoint must carry the same provenance string). Returns (acc, diag, per-block diag); the
    checkpoint file is removed at the end."""
    import os
    gs = np.arange(2, N2 // 2 + 1, 2); T = Tables(N2, z)
    de = DEDGES if dedges is None else dedges
    params = np.concatenate([[N1, N2, z, nchunk, nblk], np.asarray(de, np.int64)]).astype(np.int64)
    if os.path.exists(ckpt):
        c = np.load(ckpt); acc, done = c['acc'], list(c['done'])
        assert str(c['provenance']) == provenance, 'checkpoint from another commit'
        if 'params' in c.files:                                  # review: same partition and count, or refuse
            assert np.array_equal(c['params'], params), 'checkpoint with other N1, N2, z, nchunk, nblk or d bins'
    else: acc, done = None, []
    for k in range(nchunk):
        if k in done: continue
        a = gap_subset_blocks(N1, N2, z, nproc, gs[k::nchunk], nblk=nblk, dedges=dedges, T=T)
        acc = a if acc is None else acc + a; done.append(k)
        np.savez(ckpt, acc=acc, done=np.array(done), provenance=provenance, params=params); log(f'chunk {k} done')
    W = (N2 - N1) // nblk
    db = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < nblk - 1 else N2) for b in range(nblk)])
    os.remove(ckpt)
    return acc, float(db.sum()), db
