"""Exp 227: diagnostics for the failed exp 225 P1 at [1e7, 1.1e7). (1) Slicing: the far/near terms of block 0 (N in
[1e7, 1.005e7)) with S = 5 and S = 40 slices (a bias from treating a slice at its mean N would show here). (2) e(N) from
the primes (psi directly) against the zeros, band mean. (3) The exact z-centred HL piece (primelab.windowvar.exact_hl_piece)
against the closed form. Usage: python3 check227_1e7.py -> check227_1e7_out.txt"""
import os, sys, time, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.pairterms import slice_terms
from primelab.sieve import mangoldt_upto
from primelab.windowvar import steady, e_band, E_zeros, exact_hl_piece, vhl_closed
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
N1 = 10 ** 7; N2 = N1 + N1 // 10; de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
r = np.load(os.path.join(HERE, 'far227_1e7.npz')); db = r['diagb']; dg = db.sum()
out = [provenance_line()]
# (2) e from primes vs zeros
gam = np.load(os.path.join(HERE, '../exp193_zeros_dial/zeros193.npy'))
lam = mangoldt_upto(N2 + 10); cps = np.concatenate([[0.0], np.cumsum(lam)])
Ns = np.arange(N1, N2, 200); ep = np.mean([(cps[n + 1] - cps[n // 2 + 1] - n / 2) ** 2 / (n / 2) for n in Ns])
ez = e_band(N1, N2, 0.5, 1.0, gam)
out.append(f'(2) e(N) band mean, window (N/2, N): primes {ep:.4f}, zeros {ez:.4f}')
for n in (N1, (N1 + N2) // 2, N2 - 2):
    out.append(f'    N={n}: E from primes {cps[n + 1] - cps[n // 2 + 1] - n / 2:+.1f}, from zeros {E_zeros(n, 0.5, 1.0, gam):+.1f}')
# (3) exact HL piece vs closed form
t = time.time(); piece, sb = exact_hl_piece(N1, N2, 0.5, 1.0, z=Z, S=50); L = math.log(0.5 * (N1 + N2))
closed = 4.0 * 0.5 * vhl_closed(0.5, 1.0) / (L * L - 2 * L + 2 - math.pi ** 2 / 6)
out.append(f'(3) HL piece in D4 units: exact {piece:+.5f} (Sbar {sb:.4f}), closed form {closed:+.5f}; {time.time() - t:.0f} s')
# (1) slicing on block 0
W = (N2 - N1) // 20; b0, b1 = N1, N1 + W
for S in (5, 40):
    t = time.time(); e = np.unique([int(v) + int(v) % 2 for v in np.linspace(b0, b1, S + 1)])
    o = slice_terms(N1, N2, Z, REG, de, e)
    far = -2 * o['far']['TOTAL'].sum() / db[0]; near = -2 * o['near']['TOTAL'].sum() / db[0]
    fu = -2 * o['far']['UP'].sum() / db[0]; nu = -2 * o['near']['UP'].sum() / db[0]
    out.append(f'(1) block 0, S={S:2d}: TOTAL far {far:+.5f} near {near:+.5f}; UP far {fu:+.5f} near {nu:+.5f} (block-0 diag units); {time.time() - t:.0f} s')
    txt = '\n'.join(out); print(txt, flush=True); open(os.path.join(HERE, 'check227_1e7_out.txt'), 'w').write(txt + '\n')
