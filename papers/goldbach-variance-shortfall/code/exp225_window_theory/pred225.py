"""Exp 225: no-count prediction of D4's steady far-window part from (a) HL's implied variance of the far window's prime
count in closed form, V_HL = (log(2/pi) - gamma) N/2 (Montgomery-Soundararajan's H(log(x/H) + 1 - gamma - log 2pi) with
log(x/H) averaged over x in (N/2, N), H = N/2: 2 log 2 - 1), and (b) the true squared count error e_N = E_N^2/(N/2) from
zeta zeros (zeros225.E_zeros). Constant-S2 reduction (exp 223 win223): D4_far ~ (1/diag) sum_N Sbar_N (N/2) [V_HL/(N/2) - e_N].
Also: exact HL V_HL per slice (z-centred, as win223) against the closed form; Sbar and diag/(#N N/2) vs height; the large-N law.
Usage: python3 pred225.py [N1 ...] -> pred225_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table, Tables, diag
from primelab.hlspec import pair_tables
from zeros225 import E_zeros
VC = math.log(2 / math.pi) - 0.5772156649015329
def height(N1, S=200, Z=13):
    N2 = N1 + N1 // 10; M = N2 + 10
    lam = mangoldt_upto(M).copy(); lam[0::2] = 0; mu = muz_table(M, Z); d = lam - mu; d[0::2] = 0
    cd2 = np.concatenate([[0.0], np.cumsum(d * d)]); c, S2 = pair_tables(N2 // 4 + 2, Z)
    edges = np.linspace(N1, N2, S + 1).round().astype(np.int64); edges -= edges % 2
    tot = dict(SH=0.0, HLx=0.0, HLc=0.0, Z=0.0, nN=0.0, Sb=0.0)
    for s in range(S):
        a0, a1 = int(edges[s]), int(edges[s + 1]); nN = (a1 - a0) // 2; N = 0.5 * (a0 + a1 - 2)
        lo, hi = int(math.floor(N / 2)) + 1, int(N) - 3; nodd = (hi - lo + 1 + (lo % 2)) // 2
        k = np.arange(1, nodd); cnt = nodd - k
        Sbar = float((S2[1:nodd] * cnt).sum() / cnt.sum()); Q2 = cd2[hi + 1] - cd2[lo]
        Vx = (Q2 + 2 * float((c[1:nodd] * cnt).sum())) / (N / 2)       # exact HL implied variance / (N/2)
        e = E_zeros(N) ** 2 / (N / 2)
        w = nN * Sbar * N / 2
        tot['SH'] += w; tot['HLx'] += w * Vx; tot['HLc'] += w * VC; tot['Z'] += -w * e; tot['nN'] += nN; tot['Sb'] += nN * Sbar
    dg = diag(Tables(N2, Z), N1, N2)
    return dict(N1=N1, dg=dg, K=tot['SH'] / dg, HLx=tot['HLx'] / dg, HLc=tot['HLc'] / dg, Z=tot['Z'] / dg,
                Sbar=tot['Sb'] / tot['nN'], L=dg / (tot['nN'] * 0.5 * (N1 + N2) / 2))
if __name__ == '__main__':
    Hs = [int(float(a)) for a in sys.argv[1:]] or [500000, 1000000, 2000000, 3000000, 4000000]
    out = [provenance_line(), f'closed form V_HL/(N/2) = log(2/pi) - gamma = {VC:.4f}',
           'N1 | Sbar | diag/(#N <N/2>) vs ln^2 N | K = sum Sbar N/2 / diag | HL piece exact / closed | zeros piece | far_sys = HL + zeros (D4 units)']
    for N1 in Hs:
        r = height(N1); lnN = math.log(1.05 * N1)
        out.append(f'  {N1:>8d} | {r["Sbar"]:.4f} | {r["L"]:.2f} vs {lnN ** 2:.2f} | {r["K"]:.5f} | {r["HLx"]:+.4f} / {r["HLc"]:+.4f} | {r["Z"]:+.4f} | {r["HLc"] + r["Z"]:+.4f}')
    txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'pred225_out.txt'), 'w').write(txt + '\n')
