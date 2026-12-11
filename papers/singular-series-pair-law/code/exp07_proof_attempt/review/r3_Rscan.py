"""R_D(H) for D={0,2} at every integer H <= 2e6 via prefix sums (definition of section 4.1)."""
import json, time
import numpy as np
from common import primes_upto

t0 = time.time()
C = json.load(open("review/consts.json"))
C2, G, Pi2, GB0, GB2, cL, K0, Kc, K = (C[k] for k in "C2 G Pi2 GB0 GB2 c K0 Kc K".split())
S = 2 * C2
N = 2_000_010
P5 = primes_upto(N + 2)[2:]
LD = np.longdouble
s = np.zeros(N + 1); m0 = np.zeros(N + 1); f2 = np.zeros(N + 1)
s[0::6] = 6.0 * G; m0[0::6] = 6.0 * GB0; f2[0::2] = 3.0 * GB2; f2[0::3] = 0.0
for p in P5.tolist():
    s[0::p] *= (p - 2) / (p - 4)
    s[2 % p::p] *= (p - 3) / (p - 4)
    s[(-2) % p::p] *= (p - 3) / (p - 4)
    m0[0::p] *= (p - 1) / (p - 3)
    g = p * (p - 3) / (p - 2) ** 2
    f2[0::p] *= g / ((p - g) / (p - 1))
s[0] = 0; s[2] = 0   # excluded shifts (s[2] is 0 anyway on the 6|h support)
idx = np.arange(N + 1, dtype=LD)
def pref(a):
    a = a.astype(LD)
    return np.cumsum(a), np.cumsum(a * idx)
As, Bs = pref(s); a0 = m0.copy(); a0[0] = 0; A0, B0 = pref(a0); a2 = f2.copy(); a2[0] = 0; A2, B2 = pref(a2)
H = np.arange(10, N - 5)
Hf = H.astype(LD)
first = 2 * (As[H - 1] - Bs[H - 1] / Hf) - Hf + 1 + 2 * (1 - 2 / Hf)
S0 = 2 * (A0[H - 1] - B0[H - 1] / Hf) - (Hf - 1)
# M_2 sum, see derivation in report: h=2+n
T1 = (1 - 2 / Hf) * A2[H - 3] - B2[H - 3] / Hf                      # n=1..H-3, weight 1-(n+2)/H
T2 = (1 + 2 / Hf) * (A2[H + 1] - A2[1]) - (B2[H + 1] - B2[1]) / Hf  # m=2..H+1, weight 1-(m-2)/H
S2 = T1 + T2 + (1 - 1 / Hf) * f2[1] - (Hf - (1 - 2 / Hf))
R = (first - S0 - 2 * S2).astype(float)
np.save("review/R_scan.npy", R.astype(np.float32))
L = np.log(H.astype(float))
Q0 = -(L * L / 2 + cL * L + K0) / S
Q2 = -np.log(3.0) * Pi2
d0 = (S0 - 1).astype(float) - Q0
d2 = (S2 - 1).astype(float) - Q2
for Hq in (10**5, 10**6):
    j = Hq - 10
    print("H=%d  R=%+.8f  thm3(2) diff h0=0: %+.3e  h0=2: %+.3e" % (Hq, R[j], d0[j], d2[j]))
print("\nwindow            mean(R)     rms(R)     min       max     | rms d0   rms d2")
for a, b in ((10**2, 10**3), (10**3, 10**4), (10**4, 10**5), (10**5, 2 * 10**5), (2 * 10**5, 5 * 10**5), (5 * 10**5, 10**6), (10**6, 2 * 10**6)):
    r = R[a - 10:b - 10]
    print("[%7d,%7d)  %+.5f  %.5f  %+.5f  %+.5f | %.2e %.2e" % (a, b, r.mean(), np.sqrt((r**2).mean()), r.min(), r.max(),
          np.sqrt((d0[a - 10:b - 10]**2).mean()), np.sqrt((d2[a - 10:b - 10]**2).mean())))
print("\nR near 1e6:", " ".join("%+.4f" % R[10**6 - 10 + k] for k in range(-6, 7)))
print("R at H=999983 (prime): %+.5f ; H=1000003 (prime): %+.5f; H=720720: %+.5f; H=1048576: %+.5f" % (R[999983 - 10], R[1000003 - 10], R[720720 - 10], R[1048576 - 10]))
# dependence on H mod 6
for q in (2, 3, 5, 6, 7, 30):
    r = R[10**6 - 10:2 * 10**6 - 10]; hh = H[10**6 - 10:2 * 10**6 - 10]
    print("mean R by H mod %d over [1e6,2e6):" % q, " ".join("%+.4f" % r[hh % q == a].mean() for a in range(q)))
print("t=%.1f" % (time.time() - t0))
