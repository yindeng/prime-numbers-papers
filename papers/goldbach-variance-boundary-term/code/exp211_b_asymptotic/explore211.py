"""Exp 211 exploration: is exp 207's B a boundary term? For one outer gap d, F(d, e) = S2(d) m173(d) - m4(d, e) is the
per-shape summand of M173R - M4R (fully random near pair; exp 207 showed B is the same with actual near primes). Its mean
over e is zero, so the band sum sum_{e > d} F(d, e) w(d + e) should be w(2d) * beta(d) with beta(d) a property of d alone.
Usage: python3 explore211.py Z N2 SEED NPER -> explore211_z{Z}_out.txt"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, I

def F_of(T, d, N2):
    J = (N2 - d - 4) // 2 + 1
    res, m4o = T.run(d, 0, N2 // 2, N2, full=True, m4len=J)
    s2m = res[..., I['M173R']].sum() / res[..., I['CNT']].sum()
    e = 2 * np.arange(J); F = s2m - m4o[:, 1]
    keep = e > d
    return e[keep], F[keep], s2m

def wband(s, N1, N2):
    """number of odd x >= 1 with N1 <= 2x + s < N2 (s even)"""
    lo = np.maximum((N1 - s + 1) // 2, 1); hi = (N2 - s - 1) // 2
    lo = lo + (lo % 2 == 0); hi = hi - (hi % 2 == 0)
    return np.where(hi >= lo, (hi - lo) // 2 + 1, 0)

if __name__ == '__main__':
    z, N2, seed, nper = int(sys.argv[1]), int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4])
    T = Tables(N2, z); rng = np.random.default_rng(seed)
    out = [provenance_line(), f'z = {z}, tables to {N2}']
    out.append('d  S2m173  beta_band(1-2e6)  beta_band(4-8e6)  beta_exp(H=1e5)  beta_exp(H=1e6)  partial_sum_to_d')
    for k in range(1, 7):
        for d in sorted(set(2 * rng.integers(10 ** (k - 1) // 2 + 1, 10 ** k // 2 + 1, nper))):
            d = int(d)
            if 2 * d > 8e6: continue
            e, F, s2m = F_of(T, d, N2)
            r = []
            for (a, b) in ((10 ** 6, 2 * 10 ** 6), (4 * 10 ** 6, 8 * 10 ** 6)):
                if 2 * d < a: r.append((F * wband(d + e, a, b)).sum() / wband(np.array([2 * d]), a, b)[0])
                else: r.append(float('nan'))
            for H in (1e5, 1e6):
                r.append((F * np.exp(-(e - d) / H)).sum())
            # partial sum over even e in (0, d] needs e <= d: recompute F there
            out.append(f'{d:8d}  {s2m:.5f}  ' + '  '.join(f'{v:+.4f}' for v in r))
            print(out[-1], flush=True)
    open(os.path.join(HERE, f'explore211_z{z}_out.txt'), 'w').write('\n'.join(out) + '\n')
