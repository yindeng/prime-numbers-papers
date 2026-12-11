"""Exp 293: grade pred293.txt from count293_1e9.txt (and dev293_1e8.txt for P2), serial293_out.txt.  Usage: python3 grade293.py"""
import math, re
import numpy as np
from predict293 import K, read
D = read(['dev293_1e8.txt', 'count293_1e9.txt']); N9, N8 = 10 ** 9, 10 ** 8; H = 200
P = lambda ok: 'PASS' if ok else 'FAIL'
cov9 = np.array([D[(N9, h)][0] for h in range(1, H + 1)]); cov8 = np.array([D[(N8, h)][0] for h in range(1, H + 1)])
Kh = np.array([K(h) for h in range(1, H + 1)])
sg = all(np.sign(cov9) == np.sign(Kh)); r = np.corrcoef(cov9, Kh)[0, 1]
print(f"P1 signs agree for all h<=200: {sg}; Pearson r = {r:.5f} (>= 0.995) -> {P(sg and r >= 0.995)}")
shr = np.abs(cov9 - Kh) < np.abs(cov8 - Kh); g1 = (cov9[0] - Kh[0]) * math.log(N9)
print(f"P2 gap shrinks for {shr.sum()}/{H} lags; h=1: Cov={cov9[0]:.4f} (pred -1.2515 +- 0.002), gap*lnN={g1:.3f} -> {P(shr.all() and abs(cov9[0] + 1.2515) <= 0.002)}")
a, b = 1.5282, 0.1079; L = math.log(N9); res = cov9 - (Kh * (1 - a / L) + b / L)
print(f"P3 fitted law: rms residual {np.sqrt(np.mean(res**2)):.4f} (<= 0.020), max |res| {np.abs(res).max():.4f} (<= 0.055) -> {P(np.sqrt(np.mean(res**2)) <= 0.020 and np.abs(res).max() <= 0.055)}")
z = np.array([D[(N9, h)][1] * math.sqrt(N9) for h in range(1, H + 1)])
ok4 = np.abs(z).max() <= 4 and 0.8 <= np.sqrt(np.mean(z ** 2)) <= 1.2 and abs(z.mean()) <= 0.3
print(f"P4 parity autocorrelations: max|z| {np.abs(z).max():.2f}, rms {np.sqrt(np.mean(z**2)):.3f}, mean {z.mean():+.3f} -> {P(ok4)}")
s = open('serial293_out.txt').read(); m = re.search(r"min p = ([\d.e-]+)", s)
c = open('calibrate293_out.txt').read(); pc = float(re.search(r"calibrated p\(X >= obs\) = ([\d.]+)", c)[1])
# after review: the nabla psi^2_k are correlated, so Fisher's chi^2 law is invalid; use the random-bit calibration (calibrate293.py)
print(f"P5 serial test: per-k min p = {m[1]} (each per-k p is valid on its own); combined Fisher statistic, calibrated against 400 random-bit sequences: p = {pc:.4f} -> {P(pc > 0.001 and float(m[1]) > 1e-4)}")
run = int(re.search(r"LONGESTRUN (\d+)", open('count293_1e9.txt').read())[1])
print(f"P6 longest run {run} in [26, 34] -> {P(26 <= run <= 34)}")
print("worst lags of the fitted law:", sorted(((h + 1, round(res[h], 4)) for h in range(H)), key=lambda t: -abs(t[1]))[:6])
print("gap*lnN at h=1 by N:", [round((D[(N, 1)][0] - K(1)) * math.log(N), 3) for N in (10**6, 10**7, 10**8, 10**9)])
