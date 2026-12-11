"""Exp 207's 4-point correction B = 2 (M173 - M4N) / diag on a random sample of outer gaps g = d, with a jackknife over
random gap groups. Moved from exp209 (`run209.py`: gap sampling, worker and accumulation loop; `grade209.py`: `parts`),
logic unchanged; the script's checkpoint file and log line are now arguments.

B has no prime-count noise (each gap's contribution is a smooth function of local factors), so a few percent of the gaps
give it to about 1%. Same SEED -> same kept gaps and the same groups, whatever z, so runs at different z on one band share
their sample and can be compared group by group.
"""
import time
import numpy as np
from multiprocessing import Pool
from .paracount import BANDS, NSTAT, I, regions, jk

DEDGES = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 4, 3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5, 10 ** 6, 3 * 10 ** 6, 10 ** 7], np.int64)
NG = 40
CH = 32
_T = None

def sample_gaps(N2, gfrac, seed, ng=NG):
    """Each even 2 <= g <= N2/2 kept with probability gfrac (default_rng(seed)); kept gaps in random order and their group
    (0..ng-1). Returns (gs, gr, number of candidate gaps)."""
    gall = np.arange(2, N2 // 2 + 1, 2)
    rng = np.random.default_rng(seed)
    keep = rng.random(len(gall)) < gfrac
    grp = rng.integers(0, ng, len(gall))
    gs, gr = gall[keep], grp[keep]
    order = rng.permutation(len(gs))
    return gs[order], gr[order], len(gall)

def _work(args):
    gs, N1, N2, full, dedges = args
    nb, nd = len(BANDS) - 1, len(dedges) - 1
    res = np.zeros((len(gs), nb, nd, NSTAT))
    for i, g in enumerate(gs):
        res[i] = _T.run(int(g), 0, N1, N2, dedges=dedges, full=bool(full))
    return res

def run_sample(T, N1, N2, gs, gr, nproc, dedges=DEDGES, ng=NG, full=0, on_checkpoint=None, every=100):
    """Sum T.run(g, 0, N1, N2) (Goldbach reading) over the kept gaps into acc[ng, bands, d bins, NSTAT] by group.
    on_checkpoint(acc, done_chunks, nchunks, ngaps_done) is called every `every` chunks of CH gaps and at the end.
    Uses fork: T must be built before the call."""
    global _T
    _T = T
    nb, nd = len(BANDS) - 1, len(dedges) - 1
    acc = np.zeros((ng, nb, nd, NSTAT))
    chunks = [(gs[i:i + CH], N1, N2, full, dedges) for i in range(0, len(gs), CH)]
    with Pool(nproc) as pool:
        for ci, res in enumerate(pool.imap(_work, chunks)):
            for k in range(res.shape[0]):
                acc[gr[ci * CH + k]] += res[k]
            if on_checkpoint and ((ci + 1) % every == 0 or ci + 1 == len(chunks)):
                on_checkpoint(acc, ci + 1, len(chunks), min((ci + 1) * CH, len(gs)))
    return acc

def b_num(acc, m):
    """Per-group numerator of B in the cells of mask m."""
    return acc[:, m, I['M173']].sum(1) - acc[:, m, I['M4N']].sum(1)

def b_den(z):
    """Per-group denominator diag * f / 2 / G (f = sampled fraction), z an npz-like mapping of a run."""
    G = z['acc'].shape[0]
    f = float(z['ngaps_done']) / float(z['ngaps']) * float(z['gfrac'])
    return np.full(G, float(z['diag']) * f / 2.0 / G)

def b_masks(z):
    """exp 207's regions plus UP split into d in (0,1e4], (1e4,1e5], (1e5,1e6], (1e6,1e7] (keys as in exp 209)."""
    acc = z['acc']; G, nb, nd = acc.shape[:3]; R = regions(nb, nd); hi = z['dedges'][1:]
    up = R['UP']
    R = {k: R[k] for k in ('TOTAL', 'UP', 'LOW', 'TOP', 'CELL', 'SHORT')}
    for lo_, hi_ in ((0, 1e4), (1e4, 1e5), (1e5, 1e6), (1e6, 1e7)):
        R[f'UP d in ({lo_:.0e},{hi_:.0e}]'] = up & ((hi > lo_) & (hi <= hi_))[None, :]
    return R

def b_parts(z):
    """exp 209's `parts`: per region ((B, se), (B_random, se)); B_random only for FULL runs, else (nan, nan)."""
    acc = z['acc']; den = b_den(z)
    out = {}
    for k, m in b_masks(z).items():
        b = jk(b_num(acc, m), den)
        if int(z['full']):
            sc = acc[:, m, I['NEAR']].sum() / max(acc[:, m, I['NEAR']].sum(), 1e-300)  # all kept gaps had the random pass
            br = jk((acc[:, m, I['M173R']].sum(1) - acc[:, m, I['M4R']].sum(1)) * sc, den)
        else: br = (np.nan, np.nan)
        out[k] = (b, br)
    return out
