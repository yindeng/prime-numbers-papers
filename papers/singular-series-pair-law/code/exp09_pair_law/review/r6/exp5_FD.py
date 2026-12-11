#!/usr/bin/env python3
"""R6 experiment 5 (interface main6 <-> models <-> main1), d = 2 (delta = 1).
Direct F_D(H) from the definition (md:F) -- via s_D(2h') = 2 s_inf(h'), s_D(odd) = 0 -- against
Q_D(ln H) with the constants of the table in Remark md:rem:num, and against 2 R(H/2).
Euler products over p <= P with the tail p > P put in analytically (tau = sum_{p>P} p^-2)."""
import sys, math
import numpy as np
def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
HMAX = int(float(sys.argv[1])); PBIG = int(float(sys.argv[2]))
N = HMAX + 2
P = primes_upto(max(PBIG, N + 1)); pp = P[P >= 5].astype(np.float64)
lp = math.log(PBIG); tau = (1 / (PBIG * lp)) * (1 - 1 / lp + 2 / lp ** 2 - 6 / lp ** 3)
B = math.exp(np.sum(np.log1p(-4.0 / (pp - 2) ** 2)) - 4 * tau)
B0 = math.exp(np.sum(np.log1p(-2.0 / ((pp - 2) * (pp - 1)))) - 2 * tau)
B1 = math.exp(np.sum(np.log1p(-(pp - 4) / ((pp - 2) ** 2 * (pp - 1)))) - tau)
f0 = np.ones(N + 1); f1 = np.ones(N + 1); m0 = np.ones(N + 1); m1 = np.ones(N + 1)
for p in P[(P >= 5) & (P <= N)]:
    p = int(p)
    f0[p::p] *= (p - 2) / (p - 4); f1[p::p] *= (p - 3) / (p - 4)
    m0[p::p] *= (p - 1) / (p - 3); m1[p::p] *= (p - 3) * (p - 1) / (p * p - 5 * p + 7)
idx = np.arange(N + 1); three = (idx % 3 == 0)
S = np.zeros(N + 1); S[2:N] = 3.0 * B * three[2:N] * f0[2:N] * f1[1:N - 1] * f1[3:N + 1]
M0 = 3.0 * B0 * three * m0; TH = 1.5 * B1 * (~three) * m1
SD, cD, KD = 1.32032363, 2.68545558, 2.93767436
print("%12s %14s %14s %12s %12s %12s" % ("H_D", "F_D(H_D)", "Q_D(ln H_D)", "F_D-Q_D", "2R(H_D/2)", "F-Q-2R"))
x = 100.0; Hs = []
while x <= HMAX * 1.0001:
    for f in (1.0, 2.3, 4.7):
        if x * f <= HMAX: Hs.append(x * f)
    x *= 10
for H in Hs:          # H = reduced H = H_D/2
    h = np.arange(1, int(math.ceil(H)) + 2, dtype=np.float64); hi = h.astype(np.int64)
    w = np.clip(1 - h / H, 0, None)
    t_s = 2 * np.sum((w * (S[hi] - 1))[1:]); t_0 = 2 * np.sum(w * (M0[hi] - 1))
    wp = np.clip(1 - np.abs(1 + h) / H, 0, None); wm = np.clip(1 - np.abs(1 - h) / H, 0, None)
    t_1 = np.sum((wp + wm) * (TH[hi] - 1)); R = t_s - t_0 - 2 * t_1
    HD = 2 * H
    k = np.arange(-int(HD) - 1, int(HD) + 2); wk = np.clip(1 - np.abs(k) / HD, 0, None)
    EvOd = np.sum(wk[k % 2 == 0]) - np.sum(wk[k % 2 != 0])
    sx = 1 + 2 * max(0.0, 1 - 2 / HD)
    FD = 2 * t_s + EvOd - 2 * sx
    L = math.log(HD); QD = -(0.5 * L * L + cD * L + KD) / SD
    print("%12.1f %14.6f %14.6f %12.6f %12.6f %12.6f" % (HD, FD, QD, FD - QD, 2 * R, FD - QD - 2 * R), flush=True)
