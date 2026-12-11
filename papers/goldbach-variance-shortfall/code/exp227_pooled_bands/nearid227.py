"""Exp 227: the near term by modulus (the analogue of lagid227.py). For the near window (odd x < N/2), with raw Lambda,
near_N = sum_k c(k) [G(k) - S2(k) cnt(k)], G(k) = sum_x Lambda_x Lambda_{x+2k}; and c(k) = S2(k) - 4 small(k) with
S2 = 4 C2 sum_{d|k} f(d), small = C_z sum_{d|k, d|P(z)} f(d) (P(z) = product of odd primes <= z), so
  near_N = 4 sum_d f(d) [C2 - C_z 1_{d | P(z)}] U_d,   U_d = sum_{d|k} [G(k) - S2(k) cnt(k)]
     = 1/2 [sum_r L_r^2 - sum Lambda^2] - sum_{d|k} S2 cnt   (L_r: raw class sums; first order in the class count errors).
Also the near window's count error E_near = sum (Lambda - mu_z) over the window. Units: D4 per N.
Usage: python3 nearid227.py N [N ...] -> nearid227_out.txt (appended)"""
import os, sys, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto, primes_upto
from primelab.paracount import muz_table
from primelab.hlspec import pair_tables
Z = 13
C2 = math.exp(sum(math.log1p(-1.0 / (p - 1.0) ** 2) for p in primes_upto(10 ** 7)[1:]))
Cz = math.prod(1 - 1.0 / (p - 1.0) ** 2 for p in primes_upto(Z)[1:]); Pz = math.prod(int(p) for p in primes_upto(Z)[1:])
def fsieve(X):
    f = np.ones(X + 1); f[0] = 0; f[2::2] = 0
    for p in primes_upto(X)[1:]:
        p = int(p); f[p::p] /= (p - 2.0); f[p * p::p * p] = 0
    return f
rows = []
for N in [int(float(a)) for a in sys.argv[1:]]:
    t0 = time.time(); prov = provenance_line()
    hi = int(math.ceil(N / 2)) - 1; hi -= 1 - hi % 2; lo = 3
    lam = mangoldt_upto(N // 2 + 10).copy(); lam[0::2] = 0; mu = muz_table(N // 2 + 10, Z)
    x = lam[lo:hi + 1:2]; X = len(x); L = 1 << int(math.ceil(math.log2(2 * X)))
    F = np.fft.rfft(x, L); G = np.fft.irfft(np.conj(F) * F, L)[:X]
    c, S2 = pair_tables(X - 1, Z); k = np.arange(X); cnt = (X - k).astype(float)
    R = G - S2 * cnt; R[0] = 0; c[0] = 0
    dN = N * (math.log(N) ** 2 - 2 * math.log(N) + 2 - math.pi ** 2 / 6); u = -2.0 / dN
    near = float((c * R).sum()); f = fsieve(X - 1); Ud = np.zeros(X); w = np.zeros(X)
    for dd in np.nonzero(f)[0]:
        Ud[dd] = R[dd::dd].sum() if dd > 1 else R.sum(); w[dd] = 4 * f[dd] * (C2 - (Cz if Pz % dd == 0 else 0.0))
    near_id = float((w * Ud).sum()); E = float((lam[lo:hi + 1:2] - mu[lo:hi + 1:2]).sum())
    top = np.argsort(-np.abs(w * Ud))[:8]
    rows.append((N, u * near, E / math.sqrt(N / 2)))
    line = (f'{prov}  N={N}: near {u * near:+.5f} = identity {u * near_id:+.5f}; smooth-d part (d | P(z)) {u * float((w * Ud)[[d for d in np.nonzero(w)[0] if Pz % d == 0]].sum()):+.5f}; '
            f'E_near/sqrt(N/2) {E / math.sqrt(N / 2):+.3f}; largest: ' + ', '.join(f'd={d}: {u * w[d] * Ud[d]:+.5f}' for d in top) + f'; {time.time() - t0:.0f} s')
    print(line, flush=True); open(os.path.join(HERE, 'nearid227_out.txt'), 'a').write(line + '\n')
if len(rows) > 2:
    a = np.array(rows); r = np.corrcoef(a[:, 1], a[:, 2])[0, 1]
    line = f'  correlation of near_N with E_near/sqrt(N/2) over {len(rows)} N: {r:+.2f}'; print(line); open(os.path.join(HERE, 'nearid227_out.txt'), 'a').write(line + '\n')
