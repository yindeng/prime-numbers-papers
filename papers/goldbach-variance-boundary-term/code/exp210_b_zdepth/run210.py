"""Exp 210 runs. Usage: python3 run210.py TAG N1 N2 GFRAC SEED NPROC Z1,Z2,...
Exp 207's 4-point correction B (primelab.bsample, Goldbach reading) over every even N in [N1, N2), on ONE random sample of
outer gaps (fraction GFRAC, default_rng(SEED), 40 random groups), computed at each z in the list in turn. The same seed
gives the same gaps and groups at every z, so ratios between z are jackknifed over the shared groups.
-> run210_TAG_z{z}.npz per z (small; committed), in exp 209's format."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, BANDS, I, diag
from primelab.bsample import sample_gaps, run_sample, DEDGES

if __name__ == '__main__':
    tag = sys.argv[1]; N1, N2 = int(float(sys.argv[2])), int(float(sys.argv[3]))
    gfrac, seed, nproc = float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    zs = [int(x) for x in sys.argv[7].split(',')]
    assert N2 // 2 <= DEDGES[-1]
    prov = provenance_line(); print(prov, flush=True)
    gs, gr, ngall = sample_gaps(N2, gfrac, seed)
    up = np.zeros((len(BANDS) - 1, len(DEDGES) - 1), bool); up[6:] = True
    for z in zs:
        t0 = time.time()
        T = Tables(N2, z); dg = diag(T, N1, N2)
        print(f'z = {z}: tables and diag {time.time() - t0:.0f} s; {len(gs)} gaps of {ngall}; diag {dg:.6e}', flush=True)
        out = os.path.join(HERE, f'run210_{tag}_z{z}.npz')

        def ckpt(acc, done, nch, ngd):
            np.savez(out, provenance=prov, acc=acc, diag=dg, N1=N1, N2=N2, z=z, gfrac=gfrac, seed=seed, full=0, bands=BANDS,
                     dedges=DEDGES, done=done, nchunks=nch, ngaps_done=ngd, ngaps=len(gs))
            f = ngd / len(gs) * gfrac
            Bt = 2 * (acc[..., I['M173']].sum() - acc[..., I['M4N']].sum()) / (dg * f)
            Bu = 2 * (acc[:, up, I['M173']].sum() - acc[:, up, I['M4N']].sum()) / (dg * f)
            print(f'  z = {z}: {done}/{nch} chunks  B total {Bt:+.5f}  UP {Bu:+.5f}  {time.time() - t0:.0f} s', flush=True)

        run_sample(T, N1, N2, gs, gr, nproc, on_checkpoint=ckpt)
        del T
