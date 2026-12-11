"""Exp 211 exploration: cumulative sums C_d(E) = sum_{d < e <= E} F(d, e) (F = S2 m173 - m4, fully random near pair) and
the same for S4 (uncentred 4-point) against log E, for a few d. Usage: python3 cumsum211.py Z N2 D1,D2,... -> stdout"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.paracount import Tables, I
z, N2 = int(sys.argv[1]), int(float(sys.argv[2])); ds = [int(x) for x in sys.argv[3].split(',')]
T = Tables(N2, z); print(provenance_line(), f'z={z}')
Es = [10 ** k for k in (2, 3, 4, 5, 6)] + [3 * 10 ** 6, 9 * 10 ** 6]
print('d S2m173 | C_d(E) for E = ' + ' '.join(f'{E:.0e}' for E in Es))
for d in ds:
    J = (N2 - d - 4) // 2 + 1
    res, m4o = T.run(d, 0, N2 // 2, N2, full=True, m4len=J)
    s2m = res[..., I['M173R']].sum() / res[..., I['CNT']].sum(); s2 = res[..., I['S2CNT']].sum() / res[..., I['CNT']].sum()
    e = 2 * np.arange(J); F = s2m - m4o[:, 1]; S4 = m4o[:, 0] - s2 * s2
    F[e <= d] = 0; S4[e <= d] = 0
    cF, cS = np.cumsum(F), np.cumsum(S4)
    row = [cF[E // 2] if E // 2 < J else np.nan for E in Es]; rs = [cS[E // 2] if E // 2 < J else np.nan for E in Es]
    print(f'{d:8d} {s2m:+.4f} S2={s2:.4f} | F: ' + ' '.join(f'{v:+8.3f}' for v in row))
    print(f'{"":26s} | S4-S2^2: ' + ' '.join(f'{v:+8.2f}' for v in rs), flush=True)
