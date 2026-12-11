"""Exp 197 runs. Usage: python3 run197.py TAG LO HI NS SEED. NS distinct uniformly random even n in [LO, HI) (default_rng(SEED),
sorted; no residue class fixed beyond parity). Per n, Goldbach half-sum (G) and pairs (0, 1/2] (P): rows
(meas_c, model_c, diag_c, meas_u, model_u) with the centred quantities of cent197.py and the uncentred ones on the same n:
meas_u = (H - K S(n))^2, model_u = model_c + (M - K S(n))^2 (= exp 173's model conditioned on n's prime divisors; its average over
n is exp 173's model, check197_out.txt). -> run197_TAG.npz (not committed)."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup, Lmax
from cent197 import Tables, cent

if __name__ == '__main__':
    tag, LO, HI, NS, seed = sys.argv[1], int(float(sys.argv[2])), int(float(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5])
    prov = provenance_line(); print(prov, flush=True); t0 = time.time()
    rng = np.random.default_rng(seed)
    ns = 2 * np.sort(rng.choice(np.arange((LO + 1) // 2, HI // 2), NS, replace=False))
    st = Setup(int(1.5 * HI / 1.6) + 1000); T = Tables(st, HI // 2 + 10)
    res = {'provenance': prov, 'n': ns}; R = {'G': [], 'P': []}
    for i, n in enumerate(ns):
        n = int(n)
        for kind in ('G', 'P'):
            c = cent(T, n, kind); K = Lmax(n, 1.0, 'sum') if kind == 'G' else n // 2
            R[kind].append((c['meas'], c['model'], c['diag'], (c['H'] - K * c['Sn']) ** 2, c['model'] + (c['M'] - K * c['Sn']) ** 2))
        if (i + 1) % 500 == 0 or i + 1 == len(ns):
            for k in R: res[k] = np.array(R[k])
            np.savez(os.path.join(HERE, f'run197_{tag}.npz'), **res)
            msg = '  '.join(f'{k}: Dc {(s[1] - s[0]) / s[2]:+.5f} Du {(s[4] - s[3]) / s[2]:+.5f}' for k, s in ((k, res[k].sum(0)) for k in R))
            print(f'{i + 1} n  {msg}  ({time.time() - t0:.0f} s)', flush=True)
