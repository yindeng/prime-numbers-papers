"""Exp 227: the predicted spread of the lag-level term lag = far - steady, per N, from exp 221's Gaussian (Wick) formula
(primelab.hlspec). lag_N = (-2/diag_N) sum_k a_k C_N(2k) with a_k = S2(2k) - Sbar (count-weighted mean Sbar) over the
window (N/2, N) of Xs odd slots, C_N(2k) = sum_j delta_j delta_{j+k} - c(2k) cnt. Var from the HL spectrum and from the
window's smoothed periodogram; a_k tapered by the pair-count fraction (1 - k/Xs) ('tap') or not ('raw').
diag_N = N (ln^2 N - 2 ln N + 2 - pi^2/6). Usage: python3 wick227.py N [N ...] -> wick227_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.hlspec import pair_tables, spectrum, bin_var, c0, smooth_periodogram
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table
Z = 13
out = [provenance_line(), 'N | Xs | Sbar | sd(lag per N) HL-spectrum raw/tap | periodogram raw/tap | sd(far-weights S2) HL tap']
for N in [int(float(a)) for a in sys.argv[1:]]:
    lo, hi = N // 2 + 1, N - 3; lo += 1 - lo % 2; hi -= 1 - hi % 2
    Xs = (hi - lo) // 2 + 1; K = Xs - 1; L = 1 << int(math.ceil(math.log2(2 * K + 2)))
    c, S2 = pair_tables(K, Z); k = np.arange(K + 1); cnt = np.clip(Xs - k, 0, None).astype(float); cnt[0] = 0
    Sbar = float((S2 * cnt).sum() / cnt.sum()); cz = c0(0.75 * N, Z)
    S = spectrum(c, cz, Xs, L)
    lam = mangoldt_upto(N + 10).copy(); lam[0::2] = 0; mu = muz_table(N + 10, Z); d = lam - mu; d[0::2] = 0
    x = d[lo:hi + 1:2]; Sp = smooth_periodogram(x, L)
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6)
    res = []
    for Sx in (S, Sp):
        for tap in (False, True):
            a = np.zeros(L); a[1:K + 1] = (S2[1:] - Sbar) * ((1 - k[1:] / Xs) if tap else 1.0)
            res.append(2 * math.sqrt(max(bin_var(Sx, a, Xs), 0.0)) / dN)
    a = np.zeros(L); a[1:K + 1] = S2[1:] * (1 - k[1:] / Xs); sfar = 2 * math.sqrt(max(bin_var(S, a, Xs), 0.0)) / dN
    out.append(f'{N:>9d} | {Xs} | {Sbar:.4f} | {res[0]:.4f} / {res[1]:.4f} | {res[2]:.4f} / {res[3]:.4f} | {sfar:.4f}')
    print(out[-1], flush=True)
txt = '\n'.join(out); open(os.path.join(HERE, 'wick227_out.txt'), 'w').write(txt + '\n'); print('written')
