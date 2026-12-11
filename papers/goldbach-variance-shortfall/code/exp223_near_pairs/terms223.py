"""Exp 223: the far- and near-window 2-point parts of Q - M173 (primelab.pairterms.slice_terms) per N block, for the
same 20 contiguous N blocks as the 4-point counts (paracount: block b holds N in [N1 + bW, N1 + (b+1)W), W = (N2-N1)//20,
the last block to N2), with S slices per block. Regions TOTAL (0, .5) and UP (.3, .5); exp 219's d bins.
Usage: python3 terms223.py N1 [S_per_block] [tag] -> terms223_{tag or N1}.npz"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pairterms import slice_terms
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13; NBLK = 20
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
ceven = lambda v: int(v) + (int(v) % 2)
def main(N1, S=10, tag=None):
    N2 = N1 + N1 // 10; W = (N2 - N1) // NBLK; t0 = time.time(); prov = provenance_line()
    de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
    bnd = [N1 + b * W for b in range(NBLK)] + [N2]
    edges, blk = [], []
    for b in range(NBLK):
        e = np.unique([ceven(v) for v in np.linspace(bnd[b], bnd[b + 1], S + 1)])
        edges += list(e[:-1]); blk += [b] * (len(e) - 1)
    edges.append(ceven(N2)); edges = np.array(edges, dtype=np.int64); blk = np.array(blk)
    out = slice_terms(N1, N2, Z, REG, de, edges)
    res = {}
    for part in ('far', 'near'):
        for r in REG:
            res[f'{part}_{r}'] = np.array([out[part][r][blk == b].sum(0) for b in range(NBLK)])
    wb = np.array([out['weight'][blk == b].sum() for b in range(NBLK)])
    np.savez(os.path.join(HERE, f'terms223_{tag or N1}.npz'), provenance=prov, N1=N1, N2=N2, S=S, dedges=de, nN_block=wb, **res)
    print(prov, f'N1={N1} S={S}/block done in {time.time() - t0:.0f} s; even N per block {wb.min()}-{wb.max()}')
if __name__ == '__main__':
    main(int(float(sys.argv[1])), int(sys.argv[2]) if len(sys.argv) > 2 else 10, sys.argv[3] if len(sys.argv) > 3 else None)
