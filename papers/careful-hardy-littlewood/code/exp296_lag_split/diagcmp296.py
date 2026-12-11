"""Exp 296, post hoc: compare replicate spreads and cross-covariances for lambda and for coin flips (diag296 outputs).
Usage: python3 diagcmp296.py > diagcmp296_out.txt"""
import numpy as np, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab.coinnull import null_stats
for fn in ('diag296_lambda_1e9.txt', 'diag296_coin_1e9.txt'):
    rows = [l.split() for l in open(fn) if l.startswith('X ')]
    x = np.array([float(r[1]) for r in rows]); v = np.array([[float(z) for z in r[2:]] for r in rows])
    N, S, RS = v[:, 0:12], v[:, 12:24], v[:, 31:].reshape(len(rows), -1, 12); g = x >= 1e7
    out = []
    for a in (3, 4, 5):
        reps = [(RS[g, r, a-1] / np.sqrt(N[g, a-1])).std(ddof=1) for r in range(RS.shape[1])]
        act = (S[g, a-1] / np.sqrt(N[g, a-1])).std(ddof=1); sd0, _ = null_stats(N[g, a-1])
        out.append(f"a={a}: actual {act:.3f} reps median {np.median(reps):.3f} coin-null median {np.median(sd0):.3f}")
    rx = np.sqrt(x[g]); C = lambda P: (lambda M: M.sum() - np.trace(M))(np.cov(P.T))
    cc = C(S[g, :8] / rx[:, None]); rcc = [C(RS[g, r, :8] / rx[:, None]) for r in range(RS.shape[1])]
    print(fn, '|', ' ; '.join(out), f'| crosscov actual {cc:+.3f} reps median {np.median(rcc):+.3f}')
