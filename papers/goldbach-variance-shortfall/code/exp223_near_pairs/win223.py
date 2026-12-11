"""Exp 223, exploration: is the all-d far term (TOTAL region) the far window's squared prime-count error? For each N
slice (the same 200 block-aligned slices as terms223), W = (N/2, N-3] (all far pairs of the TOTAL region), E = sum_W delta,
Q2 = sum_W delta^2; constant-S2 approximation far_c = Sbar [ (E^2 - Q2)/2 - sum_g c(g) cnt(g) ], cnt(g) = #odd pairs at
lag g in W. Compared with the exact far term from terms223_{N1}.npz. Usage: python3 win223.py N1"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table, Tables, diag
from primelab.hlspec import pair_tables
N1 = int(float(sys.argv[1])); N2 = N1 + N1 // 10; NBLK = 20; S = 10; Z = 13
W = (N2 - N1) // NBLK; ceven = lambda v: int(v) + (int(v) % 2)
bnd = [N1 + b * W for b in range(NBLK)] + [N2]; edges = []
for b in range(NBLK):
    e = np.unique([ceven(v) for v in np.linspace(bnd[b], bnd[b + 1], S + 1)]); edges += list(e[:-1])
edges.append(ceven(N2))
M = N2 + 10; lam = mangoldt_upto(M).copy(); lam[0::2] = 0; mu = muz_table(M, Z); d = lam - mu; d[0::2] = 0
cd = np.concatenate([[0.0], np.cumsum(d)]); cd2 = np.concatenate([[0.0], np.cumsum(d * d)])
c, S2 = pair_tables(N2 // 4 + 2, Z)
t = np.load(os.path.join(HERE, f'terms223_{N1}.npz')); farT = t['far_TOTAL'].sum()
Es, rows, Vh = [], [], []; tot_c = 0.0; tot_E2 = 0.0; tot_Q2 = 0.0; tot_HL = 0.0
for s in range(len(edges) - 1):
    a0, a1 = edges[s], edges[s + 1]; nN = (a1 - a0) // 2; N = 0.5 * (a0 + a1 - 2)
    lo, hi = int(math.floor(N / 2)) + 1, int(N) - 3                 # W = [lo, hi]
    E = cd[hi + 1] - cd[lo]; Q2 = cd2[hi + 1] - cd2[lo]
    nodd = (hi - lo + 1 + (lo % 2)) // 2                              # odd slots in [lo, hi]
    k = np.arange(1, nodd); cnt = nodd - k                            # lag g = 2k
    HL = float((c[1:nodd] * cnt).sum()); HLS = float((S2[1:nodd] * c[1:nodd] * cnt).sum())
    Sbar = float((S2[1:nodd] * cnt).sum() / cnt.sum())
    tot_E2 += nN * Sbar * E * E / 2; tot_Q2 += nN * Sbar * Q2 / 2; tot_HL += nN * Sbar * HL; tot_c += nN * HLS; Es.append(E / math.sqrt(N / 2)); Vh.append((Q2 + 2 * HL) / (N / 2))
dg = diag(Tables(N2, Z), N1, N2)
print(provenance_line())
print(f'N1={N1}: exact far(TOTAL) all d -> D4 part {-2 * farT / dg:+.4f}')
print(f'  constant-S2 approx: -(2/diag) Sbar[(E^2 - Q2)/2 - sum c cnt] = {-2 * (tot_E2 - tot_Q2 - tot_HL) / dg:+.4f}')
print(f'    pieces (D4 units): E^2 term {-2 * tot_E2 / dg:+.4f}, -Q2 term {+2 * tot_Q2 / dg:+.4f}, HL term {+2 * tot_HL / dg:+.4f}')
print(f'  HL-implied variance of E, (Q2 + 2 sum c cnt)/(N/2): mean {np.mean(Vh):+.3f} (actual E^2/(N/2): mean {np.mean(np.square(Es)):.3f})')
print(f'  window error E/sqrt(N/2) over slices: mean {np.mean(Es):+.3f}, rms {np.sqrt(np.mean(np.square(Es))):.3f}, range {min(Es):+.3f}..{max(Es):+.3f}')
