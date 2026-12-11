"""Exp 222: predict exp 207's D4 = 2 (M4N - Q) / diag in d bins and p/N regions from prime PAIRS alone (exp 221's far-window
term, near pair at its HL mean S2(g) per N):
  D4_pred = -(2 / diag) sum_{g in bin} S2(g) sum_{N in band} sum_{(m, m+g) admissible for N} [delta_m delta_{m+g} - c(g)].
Admissible for N, region p/N in [a, b): far pair m < u = m+g with m > N/2 (o > g), x = N - u in [aN, bN), x >= 3.
Exact up to N slices: N in [N1, N2) split into S slices, each treated at its mid N with weight = #even N in the slice;
per slice, FFT cross-correlation of delta on (N/2, N) with delta on (N(1-b), min(N(1-a), N-3)].
Usage: python3 pair222.py N1 [S] [tag] -> pair222_{tag or N1}.npz, printed (N2 = 1.1 N1, z = 13, exp 219's d bins)."""
import os, sys, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table, Tables, diag
from primelab.hlspec import pair_tables
FR = np.array([0, .001, .002, .005, .01, .02, .05, .1, .2, .55]); Z = 13
REG = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}
def main(N1, S=200, tag=None):
    N2 = N1 + N1 // 10; t0 = time.time()
    de = np.round(FR * N1).astype(np.int64); de[-1] = max(de[-1], N2 // 2)
    M = N2 + 10; lam = mangoldt_upto(M); mu = muz_table(M, Z); d = lam - mu; d[0::2] = 0.0
    lo = N1 // 2 - 2; off = lambda v: int(v) - lo                     # arrays start at lo
    x = d[lo:M]; ind = np.zeros_like(x); ind[(np.arange(lo, M) % 2) == 1] = 1.0
    Lf = 1 << int(math.ceil(math.log2(2 * len(x) + 2))); K = N2 // 2
    edges = np.linspace(N1, N2, S + 1).round().astype(np.int64); edges -= edges % 2
    acc = {r: np.zeros(K + 1) for r in REG}; cnt = {r: np.zeros(K + 1) for r in REG}
    for s in range(S):
        a0, a1 = int(edges[s]), int(edges[s + 1]); nN = (a1 - a0) // 2
        if nN <= 0: continue
        N = 0.5 * (a0 + a1)
        m_lo, m_hi = int(math.floor(N / 2)) + 1, int(math.ceil(N)) - 1          # m in (N/2, N)
        f1 = np.zeros_like(x); f1[off(m_lo):off(m_hi) + 1] = x[off(m_lo):off(m_hi) + 1]
        i1 = np.zeros_like(x); i1[off(m_lo):off(m_hi) + 1] = ind[off(m_lo):off(m_hi) + 1]
        F1 = np.conj(np.fft.rfft(f1, Lf)); I1 = np.conj(np.fft.rfft(i1, Lf))
        for r, (ra, rb) in REG.items():
            u_lo = int(math.floor(N * (1 - rb))) + 1; u_hi = min(int(math.floor(N * (1 - ra))), int(N) - 3)
            u_lo = max(u_lo, lo)
            f2 = np.zeros_like(x); f2[off(u_lo):off(u_hi) + 1] = x[off(u_lo):off(u_hi) + 1]
            i2 = np.zeros_like(x); i2[off(u_lo):off(u_hi) + 1] = ind[off(u_lo):off(u_hi) + 1]
            acc[r] += nN * np.fft.irfft(F1 * np.fft.rfft(f2, Lf), Lf)[:K + 1]
            cnt[r] += nN * np.fft.irfft(I1 * np.fft.rfft(i2, Lf), Lf)[:K + 1]
    c, S2 = pair_tables(K // 2 + 1, Z); g = np.arange(K + 1); ev = (g % 2 == 0) & (g >= 2)
    T = Tables(N2, Z); dg = diag(T, N1, N2)
    out = {}
    for r in REG:
        term = np.zeros(K + 1); term[ev] = S2[g[ev] // 2] * (acc[r][ev] - c[g[ev] // 2] * np.round(cnt[r][ev]))
        out[r] = np.array([-2 * term[(g > de[b]) & (g <= de[b + 1])].sum() / dg for b in range(len(de) - 1)])
    out['LOW'] = out['TOTAL'] - out['UP']
    prov = provenance_line()
    np.savez(os.path.join(HERE, f'pair222_{tag or N1}.npz'), provenance=prov, dedges=de, N1=N1, N2=N2, S=S, diag=dg,
             **{f'D4pred_{r}': v for r, v in out.items()})
    lines = [prov, f'N in [{N1}, {N2}), z = {Z}, {S} N slices, {time.time() - t0:.0f} s; predicted D4 by d/N1 bin '
             + ' '.join(f'({FR[i]:g},{FR[i + 1]:g}]' for i in range(len(FR) - 1))]
    for r in ('TOTAL', 'LOW', 'UP'):
        lines.append(f'  {r:5s} ' + ' '.join(f'{v:+.4f}' for v in out[r]) + f'   all d {out[r].sum():+.4f}')
    print('\n'.join(lines)); return out
if __name__ == '__main__':
    main(int(float(sys.argv[1])), int(sys.argv[2]) if len(sys.argv) > 2 else 200, sys.argv[3] if len(sys.argv) > 3 else None)
