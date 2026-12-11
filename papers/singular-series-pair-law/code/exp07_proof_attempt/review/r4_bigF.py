"""F_D(H) - Q_D(ln H) for D={0,2} up to H=1e8 (equals R_D(H) up to the O(H^-1/2)-size error of Thm 3(2),
which r2/r3 measured at <1e-3 for H>=1e6).  s_D by direct sieve on h=6i."""
import json, time, sys
import numpy as np
from common import primes_upto

t0 = time.time()
C = json.load(open("review/consts.json"))
C2, G, Pi2, cL, K0 = C["C2"], C["G"], C["Pi2"], C["c"], C["K0"]
S = 2 * C2
N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
n6 = N // 6 + 1
P5 = primes_upto(N + 2)[2:]
s6 = np.full(n6, 6.0 * G)
small = P5[P5 < n6]
for p in small.tolist():
    inv6 = (5 * p + 1) // 6 if p % 6 == 1 else (p + 1) // 6
    s6[0::p] *= (p - 2) / (p - 4)
    s6[(2 * inv6) % p::p] *= (p - 3) / (p - 4)
    s6[(-2 * inv6) % p::p] *= (p - 3) / (p - 4)
print("small primes done t=%.1f" % (time.time() - t0), flush=True)
big = P5[P5 >= n6]
inv6 = np.where(big % 6 == 1, (5 * big + 1) // 6, (big + 1) // 6)
fac = (big - 3) / (big - 4)
for sgn in (2, -2):
    i0 = (sgn * inv6) % big
    ok = i0 < n6
    s6[i0[ok]] *= fac[ok]      # each (p,class) hits a distinct... may repeat index for different p: use multiply.at
    # correct for repeats:
    u, cnt = np.unique(i0[ok], return_counts=True)
    if (cnt > 1).any():
        # redo properly
        s6[i0[ok]] /= fac[ok]
        np.multiply.at(s6, i0[ok], fac[ok])
print("big primes done t=%.1f" % (time.time() - t0), flush=True)
s6[0] = 0.0
LD = np.longdouble
a = s6.astype(LD)
A = np.cumsum(a); B = np.cumsum(a * (6 * np.arange(n6, dtype=LD)))
del a
print("  H           F_D(H)        -S F_D        F_D - Q_D(lnH)")
out = {}
import math
Hs = sorted(set([int(round(10 ** (k / 4))) for k in range(12, int(4 * math.log10(N)) + 1)] + [10**5, 10**6, 2 * 10**6, N - 7]))
for H in Hs:
    if H >= N: continue
    j = (H - 1) // 6
    F = float(2 * (A[j] - B[j] / H) - H)
    L = math.log(H)
    QD = -(L * L / 2 + cL * L + K0) / S - 2 * math.log(3.0) * Pi2
    out[H] = F - QD
    print("%10d  %14.8f  %14.8f  %+.6f" % (H, F, -S * F, F - QD))
json.dump({str(k): v for k, v in out.items()}, open("review/r4_results.json", "w"), indent=1)
# dense log-spaced sample for rms
for lo, hi in ((10**5, 10**6), (10**6, 10**7), (10**7, 3 * 10**7), (3 * 10**7, N - 10)):
    if hi <= lo or hi >= N: continue
    Hh = np.unique(np.exp(np.linspace(np.log(lo), np.log(hi), 4000)).astype(np.int64))
    j = (Hh - 1) // 6
    F = (2 * (A[j] - B[j] / Hh.astype(LD)) - Hh.astype(LD)).astype(float)
    L = np.log(Hh.astype(float))
    d = F - (-(L * L / 2 + cL * L + K0) / S - 2 * np.log(3.0) * Pi2)
    print("[%.0e,%.0e): mean %+.5f rms %.5f min %+.5f max %+.5f" % (lo, hi, d.mean(), np.sqrt((d * d).mean()), d.min(), d.max()))
print("t=%.1f" % (time.time() - t0))
