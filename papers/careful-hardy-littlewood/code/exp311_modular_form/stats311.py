"""Exp 311: the parity-principle tests for a(n) = tau(n)/n^{11/2} and lambda.  Reads a311.bin (from ./tau311).
Usage: python3 stats311.py > stats311_out.txt"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
print(provenance_line())
P = lambda ok: 'PASS' if ok else 'FAIL'
a = np.fromfile('a311.bin', dtype=np.float64); N = len(a)
A = np.concatenate([[0.0], a])                     # A[n] = a(n), n = 1..N
M = N + 25
spf = np.zeros(M + 1, dtype=np.int64)
for p in range(2, int(M ** 0.5) + 1):
    if spf[p] == 0:
        s = spf[p * p::p]; s[s == 0] = p; spf[p * p::p] = s
idx = np.arange(M + 1); spf[(spf == 0) & (idx >= 2)] = idx[(spf == 0) & (idx >= 2)]
Om = np.zeros(M + 1, dtype=np.int16); rem = idx.copy()
while True:
    mask = rem > 1
    if not mask.any(): break
    q = spf[rem[mask]]; Om[mask] += 1; rem[mask] //= q
lam = np.where(Om % 2 == 0, 1.0, -1.0); lam[0] = 0
isp = (Om == 1)
F = {'a': A, 'lambda': lam[:N + 1]}
# A1
grid = np.unique(np.logspace(4, math.log10(N), 40).astype(int))
for name, f in F.items():
    cs = np.cumsum(f); env = np.maximum.accumulate(np.abs(cs)); s = np.polyfit(np.log(grid), np.log(env[grid]), 1)[0]
    lo, hi = (-1, 0.45) if name == 'a' else (0.35, 0.65)
    print(f"A1 {name}: envelope slope {s:.3f} (in [{lo}, {hi}]) -> {P(lo <= s <= hi)};  |S(N)|/sqrt N = {abs(cs[N]) / math.sqrt(N):.3f}")
# A2
for name, f in F.items():
    zs = []
    for h in range(1, 21):
        x = f[1:N - 20 + 1] * f[1 + h:N - 20 + 1 + h]; zs.append(x.sum() / math.sqrt((x * x).sum()))
    zs = np.array(zs); rms = math.sqrt(np.mean(zs ** 2))
    print(f"A2 {name}: z(h) h=1..20 = {' '.join(f'{v:+.2f}' for v in zs)};  max {np.abs(zs).max():.2f}, rms {rms:.2f} -> {P(np.abs(zs).max() <= 4 and 0.5 <= rms <= 1.6)}")
# A3
O = Om[1:N - 2 + 1]
for name, f in F.items():
    zs = []
    for h in (1, 2):
        g = f[1 + h:N - 2 + 1 + h]
        for k in range(1, 7):
            x = g[O == k]; zs.append(x.sum() / math.sqrt((x * x).sum()))
    zs = np.array(zs); rms = math.sqrt(np.mean(zs ** 2))
    print(f"A3 {name}: z(k,h) = {' '.join(f'{v:+.2f}' for v in zs)};  max {np.abs(zs).max():.2f}, rms {rms:.2f} -> {P(np.abs(zs).max() <= 4 and 0.5 <= rms <= 1.6)}")
# A4
ap = A[1:][isp[1:N + 1]]; Z = ap.sum() / math.sqrt((ap * ap).sum())
print(f"A4 sum over primes p <= N of a(p): Z = {Z:+.3f} (|Z| <= 4) -> {P(abs(Z) <= 4)};  number of primes {len(ap)}, mean a(p)^2 = {np.mean(ap ** 2):.4f} (Sato-Tate: 1)")
# A5
def smooth_part(y):
    s = np.ones(N + 1, dtype=np.int64); n = np.arange(N + 1, dtype=np.int64)
    for p in range(2, int(y) + 1):
        if spf[p] != p: continue
        pk = p
        while pk <= N:
            s[pk::pk] *= p; pk *= p
    return s
def prodlim(y):
    r = 1.0
    for p in range(2, int(y) + 1):
        if spf[p] == p: r *= (1 - 1 / p) / (1 - A[p] / p + 1 / p ** 2)
    return r
ok = True
for y, tol in ((10, 0.05), (100, 0.10)):
    s = smooth_part(y); gs = A[s[1:]]; m = gs.mean(); pl = prodlim(y); good = abs(m / pl - 1) <= tol; ok &= good
    print(f"A5(i) y={y}: mean(g_s) {m:.5f}  limit {pl:.5f}  ratio {m / pl:.4f} (within {tol:.0%}) -> {'ok' if good else 'OUT'}")
mean_a = A[1:].mean()
for y in (N ** 0.5, N ** (1 / 3)):
    s = smooth_part(y); gs = A[s[1:]]; gl = A[np.arange(1, N + 1) // s[1:]]
    assert np.allclose(gs * gl, A[1:], rtol=1e-9, atol=1e-12)
    pr = gs.mean() * gl.mean(); good = abs(mean_a) <= 0.05 * abs(pr); ok &= good
    print(f"A5(ii) y=N^{math.log(y) / math.log(N):.3f}: mean(g_s) {gs.mean():+.5f} mean(g_l) {gl.mean():+.5f} product {pr:+.3e}; mean(a) {mean_a:+.3e} ratio {mean_a / pr:+.4f} -> {'ok' if good else 'OUT'}")
print(f"A5 -> {P(ok)}")
# A6
m = np.arange(1, math.isqrt(N) + 1); sq = A[m * m]; Zs = sq.sum() / math.sqrt((sq * sq).sum())
print(f"A6 squares: sum_{{m<=sqrt N}} a(m^2) = {sq.sum():+.3f}, Z_sq = {Zs:+.3f} (|Z| <= 4) -> {P(abs(Zs) <= 4)};  lambda: sum lambda(m^2) = {int(lam[m * m].sum())} = sqrt N exactly")
