"""Exp 227: per-N far term, its constant-Sbar part 4 T_1, lag = far - 4 T_1, near term, and the two windows' centred count
errors E_far (odd m in (N/2, N-3]) and E_near (odd x in [3, N/2)), at a list of N; correlations across N.
Units D4 per N. Usage: python3 corr227.py N [N ...] -> corr227_out.txt"""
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
    return np.fft.irfft(np.conj(F) * F, L)[:X], X
rows = []
for N in [int(float(a)) for a in sys.argv[1:]]:
    lam = mangoldt_upto(N + 10).copy(); lam[0::2] = 0; mu = muz_table(N + 10, Z); d = lam - mu; d[0::2] = 0
    lo = N // 2 + 1; lo += 1 - lo % 2; hi = N - 3; hi -= 1 - hi % 2
    C, X = pairs(d[lo:hi + 1:2]); c, S2 = pair_tables(X - 1, Z); k = np.arange(X); cnt = (X - k).astype(float)
    R = C - c * cnt; R[0] = 0; S2[0] = 0; far = float((S2 * R).sum()); T1 = float(R.sum()); Ef = float(d[lo:hi + 1:2].sum())
    h = int(math.ceil(N / 2)) - 1; h -= 1 - h % 2
    G, Xn = pairs(lam[3:h + 1:2]); cn, S2n = pair_tables(Xn - 1, Z); kn = np.arange(Xn); cntn = (Xn - kn).astype(float)
    Rn = G - S2n * cntn; Rn[0] = 0; cn[0] = 0; near = float((cn * Rn).sum()); En = float((lam[3:h + 1:2] - mu[3:h + 1:2]).sum())
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6); u = -2.0 / dN
    rows.append((N, u * far, u * 4 * T1, u * (far - 4 * T1), u * near, Ef / math.sqrt(N / 2), En / math.sqrt(N / 2)))
    print(f'N={N}: far {u * far:+.5f}, 4T1 {u * 4 * T1:+.5f}, lag {u * (far - 4 * T1):+.5f}, near {u * near:+.5f}, E_far/sqrt(N/2) {Ef / math.sqrt(N / 2):+.3f}, E_near/sqrt(N/2) {En / math.sqrt(N / 2):+.3f}', flush=True)
a = np.array(rows); names = ['far', '4T1', 'lag', 'near', 'E_far', 'E_near']
out = [provenance_line()] + [f'N={int(r[0])}: ' + ', '.join(f'{n} {v:+.5f}' for n, v in zip(names, r[1:])) for r in rows]
cm = np.corrcoef(a[:, 1:].T); out.append('correlations over ' + str(len(rows)) + ' N (rows/cols: ' + ', '.join(names) + '):')
for i, n in enumerate(names): out.append(f'  {n:7s}' + ' '.join(f'{v:+.2f}' for v in cm[i]))
# linear fits
for yn, xn in (('near', 'E_near'), ('lag', 'E_far'), ('lag', 'E_near'), ('near', 'E_far')):
    y = a[:, names.index(yn) + 1]; x = a[:, names.index(xn) + 1]; sl, ic = np.polyfit(x, y, 1); res = y - (sl * x + ic)
    out.append(f'  {yn} = {sl:+.4f} x {xn} {ic:+.4f}; residual sd {res.std(ddof=2):.4f} (sd of {yn} {y.std(ddof=1):.4f})')
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'corr227_out.txt'), 'w').write(txt + '\n')
