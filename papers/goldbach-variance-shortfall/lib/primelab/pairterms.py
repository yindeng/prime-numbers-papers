"""Origin: the far-window term is moved from exp222_pair_predict/pair222.py (exp 223); its per-slice FFT logic is
unchanged, but it now returns per-slice sums for caller-given slice edges (pair222 summed over linspace slices). The
near-window term is new (exp 223).

Exp 207's z-centred count Q(g) = sum_{N, x} Lambda_x Lambda_{x+g} delta_m delta_{m+g}, m = N - x - g > N/2,
delta = Lambda - mu_z on odd slots, minus its HL product M173 = sum S2(g) c(g), splits exactly as
  Q - M173 = S2 sum [delta_m delta_{m+g} - c]          (far: 'far' below)
           + c  sum [Lambda_x Lambda_{x+g} - S2]       (near: 'near' below)
           + sum (Lambda_x Lambda_{x+g} - S2)(delta_m delta_{m+g} - c)   (connected; HL mean = exp 207's 4-point part)
with c = c(g), S2 = S2(g) per odd slot (primelab.hlspec.pair_tables). Admissible for N and region p/N in [a, b):
x = N - m - g in [aN, bN), x >= 3, m > N/2.
Each slice [e_s, e_{s+1}) of even N is treated at the mean of its even N, with weight #even N in it (exact when a slice
holds one N). pair222 used the slice mid-point 0.5 (e_s + e_{s+1}), 1 higher; see lib/README.md's changelog."""
import math
import numpy as np
from .sieve import mangoldt_upto
from .paracount import muz_table
from .hlspec import pair_tables

def slice_terms(N1, N2, z, regions, dedges, edges):
    """-> dict with 'far', 'near': {region: array (nslice, nbin)} of the raw sums above (not divided by any diagonal),
    summed over gaps g in each d bin (dedges[b], dedges[b+1]]; 'weight': #even N per slice. regions: {name: (a, b)}.
    edges: even slice edges from N1 to N2 (increasing)."""
    M = N2 + 10; lam = mangoldt_upto(M); mu = muz_table(M, z)
    lam = lam.copy(); lam[0::2] = 0.0; d = lam - mu; d[0::2] = 0.0
    lo = 0; off = lambda v: int(v) - lo
    ind = np.zeros(M); ind[1::2] = 1.0
    K = N2 // 2; Lf = 1 << int(math.ceil(math.log2(2 * M + 2)))
    c, S2 = pair_tables(K // 2 + 1, z); g = np.arange(K + 1); ev = (g % 2 == 0) & (g >= 2)
    Sg = np.zeros(K + 1); cg = np.zeros(K + 1); Sg[ev] = S2[g[ev] // 2]; cg[ev] = c[g[ev] // 2]
    masks = [(g > dedges[b]) & (g <= dedges[b + 1]) for b in range(len(dedges) - 1)]
    ns = len(edges) - 1; nb = len(masks)
    far = {r: np.zeros((ns, nb)) for r in regions}; near = {r: np.zeros((ns, nb)) for r in regions}; w = np.zeros(ns)
    def cut(arr, a, b):
        out = np.zeros(Lf); a = max(a, 0); b = min(b, M - 1)
        if b >= a: out[a:b + 1] = arr[a:b + 1]
        return out
    corr = lambda A, Bf: np.fft.irfft(np.conj(np.fft.rfft(A)) * Bf, Lf)[:K + 1]   # sum_j A_j B_{j+g}
    for s in range(ns):
        a0, a1 = int(edges[s]), int(edges[s + 1]); nN = (a1 - a0) // 2; w[s] = nN
        if nN <= 0: continue
        N = 0.5 * (a0 + a1 - 2)                     # mean of the slice's even N (pair222 used 0.5 (a0 + a1), one more)
        # far (pair222): m in (N/2, N) with delta; u = m + g in (N(1-b), min(N(1-a), N-3)]
        m_lo, m_hi = int(math.floor(N / 2)) + 1, int(math.ceil(N)) - 1
        f1, i1 = cut(d, m_lo, m_hi), cut(ind, m_lo, m_hi)
        # near: x in [x_lo, x_hi], partner x + g < N/2 (so m > N/2), with Lambda
        h_hi = int(math.ceil(N / 2)) - 1
        n2, j2 = np.fft.rfft(cut(lam, 0, h_hi)), np.fft.rfft(cut(ind, 0, h_hi))
        for r, (ra, rb) in regions.items():
            u_lo = int(math.floor(N * (1 - rb))) + 1; u_hi = min(int(math.floor(N * (1 - ra))), int(N) - 3)
            F = corr(f1, np.fft.rfft(cut(d, u_lo, u_hi))); C = np.round(corr(i1, np.fft.rfft(cut(ind, u_lo, u_hi))))
            tf = np.where(ev, Sg * (F - cg * C), 0.0)
            # x = N - u: u in [u_lo, u_hi] <-> x in [N - u_hi, N - u_lo] (same admissible set, near side)
            x_lo, x_hi = int(math.ceil(N - u_hi)), int(math.floor(N - u_lo))
            G = corr(cut(lam, x_lo, x_hi), n2); D = np.round(corr(cut(ind, x_lo, x_hi), j2))
            tn = np.where(ev, cg * (G - Sg * D), 0.0)
            for b, mk in enumerate(masks):
                far[r][s, b] = nN * tf[mk].sum(); near[r][s, b] = nN * tn[mk].sum()
    return {'far': far, 'near': near, 'weight': w}

def block_terms(N1, N2, z, regions, dedges, nblk=20, S=10):
    """Origin: exp223_near_pairs/terms223.py `main` (moved by exp 227; logic unchanged; second use).
    slice_terms over S slices per contiguous N block (block b holds N in [N1 + bW, N1 + (b+1)W), W = (N2 - N1)//nblk,
    the last block to N2: paracount's blocks), summed per block.
    -> dict {f'{part}_{region}': array (nblk, nbin)} for part in far, near; 'nN_block': #even N per block."""
    W = (N2 - N1) // nblk
    ceven = lambda v: int(v) + (int(v) % 2)
    bnd = [N1 + b * W for b in range(nblk)] + [N2]
    edges, blk = [], []
    for b in range(nblk):
        e = np.unique([ceven(v) for v in np.linspace(bnd[b], bnd[b + 1], S + 1)])
        edges += list(e[:-1]); blk += [b] * (len(e) - 1)
    edges.append(ceven(N2)); edges = np.array(edges, dtype=np.int64); blk = np.array(blk)
    out = slice_terms(N1, N2, z, regions, dedges, edges)
    res = {}
    for part in ('far', 'near'):
        for r in regions:
            res[f'{part}_{r}'] = np.array([out[part][r][blk == b].sum(0) for b in range(nblk)])
    res['nN_block'] = np.array([out['weight'][blk == b].sum() for b in range(nblk)])
    return res

def band_accounting(m4, q, m173, db, far, near):
    """Origin: exp223_near_pairs/ana223.py `analyse` (the arithmetic, moved by exp 227; unchanged; second use).
    Inputs per N block and d bin for one region (bands already summed): m4, q, m173 = paracount's M4N, Q, M173 sums;
    far, near = slice_terms' raw sums (block_terms); db = per-block diagonal. Units of the diagonal:
      D173 = 2 (M173 - Q)/diag (shortfall), B = 2 (M173 - M4N)/diag (HL's 4-point term), D4 = D173 - B,
      far, near -> -2 x/diag, R = D4 - far - near (remainder).
    Errors: delete-one-block jackknife of the ratio (numerator and diagonal deleted together) for R and D4, per bin
    ('se_R', 'se_D4') and for the all-d sums ('se_R_all', 'se_D4_all')."""
    nb = len(db); dg = db.sum()
    num4 = 2 * (m4 - q); numB = 2 * (m173 - m4); F, Nn = -2 * far, -2 * near
    def jk(x):
        tot = x.sum(0); th = np.array([(tot - x[b]) / (dg - db[b]) for b in range(nb)])
        return np.sqrt((nb - 1) / nb * ((th - th.mean(0)) ** 2).sum(0))
    Rn = num4 - F - Nn
    out = dict(D4=num4.sum(0) / dg, B=numB.sum(0) / dg, far=F.sum(0) / dg, near=Nn.sum(0) / dg, R=Rn.sum(0) / dg,
               se_R=jk(Rn), se_R_all=jk(Rn.sum(1, keepdims=True))[0], se_D4=jk(num4), se_D4_all=jk(num4.sum(1, keepdims=True))[0])
    out['D173'] = out['D4'] + out['B']
    return out
