"""Exp 227: the far and near terms of a 2% band with one slice per block (as farhigh227.py), computed per block with
window-length FFTs instead of primelab.pairterms' full-length ones (a quarter of the memory; the 6e7 window of
pred227b.txt was killed at 14 GB with the library routine). Same definitions as pairterms.slice_terms (far: m in
(N/2, N) with delta, partner u = m + g in the region's window; near: x in the region with Lambda, partner x + g < N/2),
all-d sums only. Validated block by block against farhigh227_40000000.npz (--check). Diagonal from primelab.paracount.
Usage: python3 farlite227.py N1 [--check] -> farhigh227_out.txt (appended, tagged 'lite'), farlite227_{N1}.npz"""
import os, sys, time, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table, Tables, diag
from primelab.hlspec import pair_tables
from primelab.windowvar import steady
Z = 13; NBLK = 20; REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
N1 = int(float(sys.argv[1])); N2 = N1 + N1 // 50; check = '--check' in sys.argv
t0 = time.time(); prov = provenance_line(); M = N2 + 10
lam = mangoldt_upto(M).copy(); lam[0::2] = 0.0; mu = muz_table(M, Z); d = lam - mu; d[0::2] = 0.0
ind = np.zeros(M); ind[1::2] = 1.0
K = N2 // 2; c, S2 = pair_tables(K // 2 + 1, Z); g = np.arange(K + 1); ev = (g % 2 == 0) & (g >= 2)
Sg = np.zeros(K + 1); cg = np.zeros(K + 1); Sg[ev] = S2[g[ev] // 2]; cg[ev] = c[g[ev] // 2]
def xcorr(A, a0, B, b0, Kmax):
    """-> array over g = 0..Kmax of sum_j A[j] B[j + g] where A sits at offset a0 and B at offset b0 (lag g = (b0 + jb) - (a0 + ja))."""
    L = 1 << int(math.ceil(math.log2(len(A) + len(B)))); out = np.zeros(Kmax + 1)
    r = np.fft.irfft(np.conj(np.fft.rfft(A, L)) * np.fft.rfft(B, L), L)          # r[s] = sum_j A[j] B[j + s], s may be negative (wrapped)
    sh = b0 - a0                                                                  # lag g = s + sh
    s = np.arange(-len(A) + 1, len(B)); gg = s + sh; ok = (gg >= 0) & (gg <= Kmax)
    out[gg[ok]] = r[s[ok] % L]; return out
ceven = lambda v: int(v) + (int(v) % 2)
W = (N2 - N1) // NBLK; bnd = [N1 + b * W for b in range(NBLK)] + [N2]
far = {r: np.zeros(NBLK) for r in REG}; near = {r: np.zeros(NBLK) for r in REG}; nNb = np.zeros(NBLK)
for b in range(NBLK):
    a0, a1 = ceven(bnd[b]), ceven(bnd[b + 1]); nN = (a1 - a0) // 2; nNb[b] = nN; N = 0.5 * (a0 + a1 - 2)
    m_lo, m_hi = int(math.floor(N / 2)) + 1, int(math.ceil(N)) - 1; h_hi = int(math.ceil(N / 2)) - 1
    for r, (ra, rb) in REG.items():
        u_lo = int(math.floor(N * (1 - rb))) + 1; u_hi = min(int(math.floor(N * (1 - ra))), int(N) - 3)
        F = xcorr(d[m_lo:m_hi + 1], m_lo, d[u_lo:u_hi + 1], u_lo, K); C = np.round(xcorr(ind[m_lo:m_hi + 1], m_lo, ind[u_lo:u_hi + 1], u_lo, K))
        far[r][b] = nN * float(np.where(ev, Sg * (F - cg * C), 0.0).sum())
        x_lo, x_hi = int(math.ceil(N - u_hi)), int(math.floor(N - u_lo))
        G = xcorr(lam[x_lo:x_hi + 1], x_lo, lam[0:h_hi + 1], 0, K); D = np.round(xcorr(ind[x_lo:x_hi + 1], x_lo, ind[0:h_hi + 1], 0, K))
        near[r][b] = nN * float(np.where(ev, cg * (G - Sg * D), 0.0).sum())
    print(f'block {b} at {time.time() - t0:.0f} s', flush=True)
t1 = time.time() - t0; del lam, mu, d, ind
if check:
    ref = np.load(os.path.join(HERE, f'farhigh227_{N1}.npz'))
    for r in REG:
        for part, arr in (('far', far), ('near', near)):
            a = arr[r]; bref = ref[f'{part}_{r}'].sum(1); print(f'check {part}_{r}: max |lite - lib| / |lib| = {np.max(np.abs(a - bref) / np.maximum(np.abs(bref), 1e-9)):.2e}', flush=True)
T = Tables(N2, Z); db = np.array([diag(T, N1 + b * W, N1 + (b + 1) * W if b < NBLK - 1 else N2) for b in range(NBLK)]); dg = db.sum(); del T
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
out = [f'{prov}  N in [{N1}, {N2}), S=1/block (lite, window FFTs); terms in {t1:.0f} s, total {time.time() - t0:.0f} s']
for k, (a, bb) in (('TOTAL', (0.5, 1.0)), ('UP', (0.5, 0.7))):
    fa = -2 * far[k].sum() / dg; ne = -2 * near[k].sum() / dg; fs, e = steady(N1, N2, a, bb, gam=gam); fb = -2 * far[k] / db
    out.append(f'  {k:5s}: exact far {fa:+.4f} (blocks sd {fb.std(ddof=1):.4f}), near {ne:+.4f}; steady {fs:+.4f} (e = {e:.3f}); far - steady {fa - fs:+.4f}')
np.savez(os.path.join(HERE, f'farlite227_{N1}.npz'), provenance=prov, N1=N1, N2=N2, S=1, diagb=db, nN_block=nNb, **{f'far_{r}': far[r] for r in REG}, **{f'near_{r}': near[r] for r in REG})
txt = '\n'.join(out); print(txt, flush=True); open(os.path.join(HERE, 'farhigh227_out.txt'), 'a').write(txt + '\n')
