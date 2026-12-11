"""Exp 296: grade pred296.txt from lag296_1e11.txt, sqh296_h*.txt and split296_1e10.txt.
Usage: python3 grade296.py > grade296_out.txt"""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.coinnull import null_stats
P = lambda ok: 'PASS' if ok else 'FAIL'
print(provenance_line())
LAGS = [-12, -8, -6, -4, -3, -2, -1, 1, 2, 3, 4, 6, 8, 12]
# ---- A: lags
rows = [l.split() for l in open('lag296_1e11.txt') if l.startswith('X ')]
xs = np.array([float(r[1]) for r in rows]); pi = np.array([float(r[2]) for r in rows]); B = np.array([[float(v) for v in r[3:]] for r in rows])
sel = (xs >= 1e9) & (xs <= 1.0000001e11)
b, t = [], []
for j, h in enumerate(LAGS):
    T = {int(l.split()[1]): int(l.split()[2]) for l in open(f'sqh296_h{h}.txt') if l.startswith('T ')}
    Tv = np.array([T[int(x)] for x in xs[sel]])
    b.append((B[sel, j] / np.sqrt(pi[sel])).mean()); t.append((Tv / np.sqrt(pi[sel])).mean())
b, t = np.array(b), np.array(t)
print("A: lag  b_h (grid mean B_h/sqrt pi)  t_h (square classes)  r_h = b_h - t_h   B_h at 1e11")
for j, h in enumerate(LAGS): print(f"   {h:+3d}   {b[j]:+.3f}   {t[j]:+.3f}   {b[j]-t[j]:+.3f}   {int(B[sel][-1, j]):+d}")
r1 = np.corrcoef(b, t)[0, 1]
pos = [LAGS.index(h) for h in (-3, -1, 3)]; neg = [LAGS.index(h) for h in (-12, -6, 1, 4, 6, 12)]
diff = b[pos].mean() - b[neg].mean(); rmean = (b - t).mean()
print(f"A1 corr(b, t) over 14 lags = {r1:+.3f} (>= 0.2) -> {P(r1 >= 0.2)}")
print(f"A2 mean b over T>0 lags {b[pos].mean():+.3f} minus over strongly negative lags {b[neg].mean():+.3f} = {diff:+.3f} (>= +0.3) -> {P(diff >= 0.3)}")
print(f"A3 mean residual over lags = {rmean:+.3f} (< 0); se ~ {np.std(b-t, ddof=1)/math.sqrt(14):.3f} -> {P(rmean < 0)}")
# ---- B, C: split
rows = [l.split() for l in open('split296_1e10.txt') if l.startswith('X ')]
x = np.array([float(r[1]) for r in rows]); v = np.array([[float(z) for z in r[2:]] for r in rows])
N, S, A, RS = v[:, 0:12], v[:, 12:24], v[:, 24:31], v[:, 31:].reshape(len(rows), -1, 12)
R = RS.shape[1]; g = (x >= 1e7); rx = np.sqrt(x[g])
def sd_norm(path, n): return (path / np.sqrt(n)).std(ddof=1)
print(f"B: {g.sum()} checkpoints in [1e7, 1e10], {R} block-shuffle replicates")
inband = 0
for a in range(3, 9):
    act = sd_norm(S[g, a-1], N[g, a-1]); reps = np.array([sd_norm(RS[g, r, a-1], N[g, a-1]) for r in range(R)])
    rank = 1 + np.sum(reps < act); ok = 2 <= rank <= 32; inband += ok
    print(f"   a={a}: sd {act:.3f}; replicates median {np.median(reps):.3f} range [{reps.min():.3f}, {reps.max():.3f}]; rank {rank}/33 {'in' if ok else 'OUT'}")
print(f"B1 {inband}/6 inside (>= 5) -> {P(inband >= 5)}")
def crosscov(paths):
    C = np.cov(paths.T); return C.sum() - np.trace(C)
act_cc = crosscov(S[g, :8] / rx[:, None]); rep_cc = np.array([crosscov(RS[g, r, :8] / rx[:, None]) for r in range(R)])
print(f"B2 cross-covariance (a,b <= 8): actual {act_cc:+.4f}; replicates median {np.median(rep_cc):+.4f} range [{rep_cc.min():+.4f}, {rep_cc.max():+.4f}] -> {P(rep_cc.min() <= act_cc <= rep_cc.max())}")
okb3 = True
for a in (1, 2):
    act = (S[g, a-1] / rx).mean(); reps = np.array([(RS[g, r, a-1] / rx).mean() for r in range(R)]); below = np.sum(reps > act); okb3 &= below >= 28
    print(f"   a={a}: grid mean S/sqrt x {act:+.3f}; replicates median {np.median(reps):+.3f} range [{reps.min():+.3f}, {reps.max():+.3f}]; actual below {below}/32")
print(f"B3 -> {P(okb3)}")
names = ['A30', 'A31', 'A32', 'A40', 'A41', 'A42', 'A43']; qs = [3, 3, 3, 4, 4, 4, 4]; rig = 0
for k in range(7):
    n = x[g] / qs[k]; act = sd_norm(A[g, k], n); sd0, mn0 = null_stats(n, seed=11 + k); p5 = np.percentile(sd0, 5); ok = act < p5; rig += ok
    print(f"   {names[k]}: sd {act:.3f}; coin null 5/50% {p5:.3f} {np.median(sd0):.3f}; mean A/sqrt N {(A[g,k]/np.sqrt(n)).mean():+.3f} {'rigid' if ok else 'not rigid'}")
print(f"C {rig}/7 residue parts rigid (all 7) -> {P(rig == 7)}")
Ltot = S[g].sum(1); sdL = sd_norm(Ltot, x[g]); sd0, _ = null_stats(x[g], seed=5)
print(f"   (check: the Omega(n) <= 12 total on this grid: sd {sdL:.3f}, coin 5% {np.percentile(sd0,5):.3f})")
