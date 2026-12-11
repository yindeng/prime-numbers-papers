"""Exp 221, test T2: disjoint windows of length X (odd slots Xs = X/2) in [n_lo, n_lo + nw X); per window the centred pair
correlations C(g) - c(g)(Xs - k) by FFT, summed over absolute gap bins (edges in g), and the within-window gap-group
jackknife variance (G random gap groups, seed 221). Also the Gaussian-HL and independent-gap formulas (hl221).
Usage: python3 win221.py n_lo X nw edges(comma) tag -> win221_{tag}.npz, printed summary"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table
from hl221 import pair_tables, spectrum, bin_var, iid_var, c0, smooth_periodogram
Z, G, SEED = 13, 40, 221
def main(n_lo, X, nw, edges, tag):
    n_lo -= n_lo % 2; Xs = X // 2; M = n_lo + nw * X + 10
    lam = mangoldt_upto(M); mu = muz_table(M, Z); d = lam - mu; d[0::2] = 0.0
    K = edges[-1] // 2; c, S2 = pair_tables(K, Z)
    kb = [(e0 // 2 + 1, e1 // 2) for e0, e1 in zip(edges[:-1], edges[1:])]     # k ranges per bin (gaps e0 < g <= e1)
    grp = np.random.default_rng(SEED).integers(0, G, K + 1)
    L = 1 << int(math.ceil(math.log2(2 * Xs + 1)))
    T = np.zeros((nw, len(kb))); Vg = np.zeros((nw, len(kb))); Ve = np.zeros((nw, len(kb)))
    A = []
    for k0, k1 in kb:
        a = np.zeros(L); a[k0:k1 + 1] = 1.0; A.append(a)
    for w in range(nw):
        s = n_lo + w * X + 1; x = d[s:s + X:2]                   # odd slots s, s+2, ...
        f = np.fft.rfft(x, L); C = np.fft.irfft(f * np.conj(f), L)[:K + 1]
        C = C - c * (Xs - np.arange(K + 1))
        for b, (k0, k1) in enumerate(kb):
            v = C[k0:k1 + 1]; T[w, b] = v.sum()
            gs = np.bincount(grp[k0:k1 + 1], weights=v, minlength=G); tot = gs.sum()
            rep = (tot - gs) * G / (G - 1); Vg[w, b] = (G - 1) / G * ((rep - rep.mean()) ** 2).sum()
        Se = smooth_periodogram(x, L)
        for b in range(len(kb)): Ve[w, b] = bin_var(Se, A[b], Xs)
    nmid = n_lo + nw * X / 2; S = spectrum(c, c0(nmid, Z), Xs, L)
    hl = [bin_var(S, a, Xs) for a in A]; iid = [iid_var(S, a, Xs) for a in A]
    prov = provenance_line()
    np.savez(os.path.join(HERE, f'win221_{tag}.npz'), provenance=prov, T=T, Vg=Vg, Ve=Ve, hl=np.array(hl), iid=np.array(iid),
             edges=np.array(edges), n_lo=n_lo, X=X, nw=nw)
    out = [prov, f'{tag}: {nw} windows of X = {X} from {n_lo:.3g}; bins (gap): ' + ' '.join(f'({e0},{e1}]' for e0, e1 in zip(edges[:-1], edges[1:]))]
    ve = T.var(0, ddof=1); vg = Vg.mean(0)
    out.append('  empirical var / mean gap-group var : ' + '  '.join(f'{x:.3f}' for x in ve / vg))
    out.append('  Gaussian-HL var / Gaussian iid var : ' + '  '.join(f'{x:.3f}' for x in np.array(hl) / np.array(iid)))
    out.append('  empirical var / Gaussian-HL var    : ' + '  '.join(f'{x:.3f}' for x in ve / np.array(hl)))
    out.append('  empirical var / emp-spectrum var   : ' + '  '.join(f'{x:.3f}' for x in ve / Ve.mean(0)))
    out.append('  mean gap-group var / Gaussian iid  : ' + '  '.join(f'{x:.3f}' for x in vg / np.array(iid)))
    out.append(f'  (relative se of an empirical variance with {nw} windows: {math.sqrt(2 / (nw - 1)):.2f})')
    print('\n'.join(out)); return '\n'.join(out)
if __name__ == '__main__':
    main(int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3]), [int(float(e)) for e in sys.argv[4].split(',')], sys.argv[5])
