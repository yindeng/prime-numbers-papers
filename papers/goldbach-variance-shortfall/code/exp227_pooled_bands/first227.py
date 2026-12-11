"""Exp 227: is the lag-level term first order in the window's count error? Recompute far (hence lag = far - 4 T_1) with
delta' = delta - E_far/X on the far window (so its count error is zero), and near with Lambda' = Lambda - E_near/X_n on
the near window; the differences lag - lag', near - near' are the first-order parts (second order in E/X is negligible).
Usage: python3 first227.py N [N ...] -> first227_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table
from primelab.hlspec import pair_tables
Z = 13
def pairs(x):
    X = len(x); L = 1 << int(math.ceil(math.log2(2 * X))); F = np.fft.rfft(x, L)
    return np.fft.irfft(np.conj(F) * F, L)[:X]
out = [provenance_line(), 'N | lag | lag (window recentred) | first-order part | E_far/sqrt(N/2) | near | near (recentred) | first-order | E_near/sqrt(N/2)']
rows = []
for N in [int(float(a)) for a in sys.argv[1:]]:
    lam = mangoldt_upto(N + 10).copy(); lam[0::2] = 0; mu = muz_table(N + 10, Z); d = lam - mu; d[0::2] = 0
    lo = N // 2 + 1; lo += 1 - lo % 2; hi = N - 3; hi -= 1 - hi % 2
    x = d[lo:hi + 1:2]; X = len(x); c, S2 = pair_tables(X - 1, Z); k = np.arange(X); cnt = (X - k).astype(float); S2[0] = 0; c[0] = 0
    def lag_of(xx):
        R = pairs(xx) - c * cnt; R[0] = 0; return float((S2 * R).sum()) - 4 * float(R.sum())
    Ef = float(x.sum()); l0 = lag_of(x); l1 = lag_of(x - Ef / X)
    h = int(math.ceil(N / 2)) - 1; h -= 1 - h % 2
    y = lam[3:h + 1:2]; Xn = len(y); cn, S2n = pair_tables(Xn - 1, Z); kn = np.arange(Xn); cntn = (Xn - kn).astype(float); cn[0] = 0; S2n[0] = 0
    def near_of(yy):
        R = pairs(yy) - S2n * cntn; R[0] = 0; return float((cn * R).sum())
    En = float((y - mu[3:h + 1:2]).sum()); n0 = near_of(y); n1 = near_of(y - En / Xn)
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6); u = -2.0 / dN; s = math.sqrt(N / 2)
    rows.append((u * l0, u * l1, u * n0, u * n1, Ef / s, En / s))
    out.append(f'{N:>9d} | {u * l0:+.5f} | {u * l1:+.5f} | {u * (l0 - l1):+.5f} | {Ef / s:+.3f} | {u * n0:+.5f} | {u * n1:+.5f} | {u * (n0 - n1):+.5f} | {En / s:+.3f}')
    print(out[-1], flush=True)
a = np.array(rows)
out.append(f'sd over N: lag {a[:, 0].std(ddof=1):.4f} -> recentred {a[:, 1].std(ddof=1):.4f}; near {a[:, 2].std(ddof=1):.4f} -> recentred {a[:, 3].std(ddof=1):.4f}')
out.append(f'first-order coefficient per unit E/sqrt(N/2): lag {np.polyfit(a[:, 4], a[:, 0] - a[:, 1], 1)[0]:+.4f}, near {np.polyfit(a[:, 5], a[:, 2] - a[:, 3], 1)[0]:+.4f}; recentred lag + near: mean {(a[:, 1] + a[:, 3]).mean():+.4f}, sd {(a[:, 1] + a[:, 3]).std(ddof=1):.4f}')
txt = '\n'.join(out); print(txt[-600:]); open(os.path.join(HERE, 'first227_out.txt'), 'w').write(txt + '\n')
