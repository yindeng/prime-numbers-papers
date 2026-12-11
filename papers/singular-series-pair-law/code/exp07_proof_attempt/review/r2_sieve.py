"""D={0,2}: direct sieve for s_D(h), models M_0, M_2, and the sums in Theorem 3(2), F_D, R_D.
Everything from the definitions in sections 2, 3.2, 4.1.  Referee's own code."""
import sys, json, time
import numpy as np
import mpmath as mp
from common import primes_upto

t0 = time.time()
C = json.load(open("review/consts.json"))
C2, G, Pi2, GB0, GB2, cL, K0, Kc, K = (C[k] for k in "C2 G Pi2 GB0 GB2 c K0 Kc K".split())
S = 2 * C2
N = 2_000_010          # s_D(h) for |h| <= N
P = primes_upto(N + 2)
P5 = P[2:]

# ---- s_D(h) on h = 6 i  (s_D(h)=0 otherwise: gamma_2 = 0 for odd h, gamma_3 = 0 for 3 !| h)
n6 = N // 6 + 1
s6 = np.full(n6, 2.0 * 3.0 * G)      # gamma_2 = 2, gamma_3 = 3, generic product over p>=5
for p in P5.tolist():
    inv6 = pow(6, -1, p)
    s6[0::p] *= (p - 2) / (p - 4)                 # h = 0 mod p : (p/(p-2)) / generic
    s6[(2 * inv6) % p::p] *= (p - 3) / (p - 4)    # h = 2 mod p : (p(p-3)/(p-2)^2) / generic
    s6[(-2 * inv6) % p::p] *= (p - 3) / (p - 4)   # h = -2 mod p
print("sieve s_D done t=%.1f" % (time.time() - t0))

# spot check of s_D against brute-force local factors for a few h
def gamma_p(p, h, D=(0, 2)):
    nu = len({d % p for d in D}); nu2 = len({d % p for d in D} | {(d + h) % p for d in D})
    return (1 - nu2 / p) / (1 - nu / p) ** 2
for h in (6, 30, 2310, 510510, 1999998, 1234566):
    v = 1.0
    for p in P.tolist():
        v *= gamma_p(p, h)
    # tail p > N+2: generic
    gen_small = np.prod(1 - 4 / (P5.astype(float) - 2) ** 2)
    v *= G / gen_small
    print("  h=%8d  sieve %.12f  brute %.12f" % (h, s6[h // 6], v))
print("mean of s_D over h<=N (should be ~1): %.8f" % (s6[1:].sum() / N))

# ---- model M_0(h): 0 unless 6 | h;  M_0(6i) = 2*3*prod gbar * prod_{p|i,p>=5} (p-1)/(p-3)
m6 = np.full(n6, 6.0 * GB0)
for p in P5.tolist():
    m6[0::p] *= (p - 1) / (p - 3)
# ---- f2(n) = M_2(2+n): n even, 3 !| n ; value 2 * (3/2) * prod gbar * prod_{p|n,p>=5} g/gbar
f2 = np.zeros(N + 1)
f2[0::2] = 3.0 * GB2
f2[0::3] = 0.0
for p in P5.tolist():
    g = p * (p - 3) / (p - 2) ** 2
    gb = (p - g) / (p - 1)
    f2[0::p] *= g / gb
print("models done t=%.1f" % (time.time() - t0))

# brute-force check of models from the literal definition in 3.2
def M_def(h0, h, D=(0, 2)):
    v = 1.0
    for p in P[P <= 3000].tolist():
        g = gamma_p(p, h0)
        v *= g if (h - h0) % p == 0 else (p - g) / (p - 1)
    return v
for h in (6, 12, 30, 210, 2312, 104):
    a = m6[h // 6] if h % 6 == 0 else 0.0
    b = f2[abs(h - 2)]
    print("  h=%5d  M_0 sieve %.6f def(p<=3000) %.6f | M_2 sieve %.6f def %.6f" % (h, a, M_def(0, h), b, M_def(2, h)))

res = {}
for H in (10**3, 10**4, 10**5, 10**6, 2 * 10**6):
    L = np.log(H)
    i = np.arange(1, (H - 1) // 6 + 1)
    w = 1 - 6 * i / H
    sum_s = 2 * float(np.sum(w * s6[i]))           # sum_{h notin Delta}(1-|h|/H) s_D(h)
    F = sum_s - H                                  # F_D(H) exactly (H integer)
    first = F + 1 + 2 * (1 - 2 / H)                # sum_{h notin Delta}(1-|h|/H)(s_D-1)
    S0 = 2 * float(np.sum(w * m6[i])) - (H - 1)    # sum_{h != 0}(1-|h|/H)(M_0-1)
    # sum_{|h|<H, h != 2}(1-|h|/H)(M_2(h)-1),  h = 2+n
    h = np.arange(-(H - 1), H)
    h = h[h != 2]
    S2 = float(np.sum((1 - np.abs(h) / H) * (f2[np.abs(h - 2)] - 1)))
    Q0 = -(L * L / 2 + cL * L + K0) / S
    Q2 = -np.log(3.0) * Pi2
    R = first - S0 - 2 * S2
    QD = Q0 + 2 * Q2
    res[H] = dict(F=F, first=first, S0=S0, S2=S2, Q0=Q0, Q2=Q2, R=R,
                  d0=S0 - (1 + Q0), d2=S2 - (1 + Q2), F_minus_QD=F - QD)
    print("H=%8d  F_D=%.8f  -S F_D=%.8f   L^2/2+cL+K=%.8f" % (H, F, -S * F, L * L / 2 + cL * L + K))
    print("   h0=0: LHS=%.8f  1+Q0=%.8f  diff=%+.3e   (diff*H^.5=%+.3f)" % (S0, 1 + Q0, S0 - 1 - Q0, (S0 - 1 - Q0) * H**.5))
    print("   h0=2: LHS=%.8f  1+Q2=%.8f  diff=%+.3e   (diff*H^.5=%+.3f)" % (S2, 1 + Q2, S2 - 1 - Q2, (S2 - 1 - Q2) * H**.5))
    print("   R_D(H)=%+.6e   F-Q_D=%+.6e   (R*H^.5=%+.3f)" % (R, F - QD, R * H**.5))
    # Corollary 2 check: -S F <= S * sum_{h0} s^{(y)}(h0), y = H+2
    y = H + 2
    pp = P[P <= y].astype(float)
    s0 = np.prod(1 / (1 - np.where(pp == 2, 1, 2) / pp))
    s2y = 2.0 * 0.0  # gamma_3(2)=0
    print("   Cor.2: -S F=%.4f <= S*s^(y)(0)=%.4f ; (e^g ln H)^2=%.4f" % (-S * F, S * s0, (np.exp(np.euler_gamma) * L) ** 2))
json.dump({str(k): v for k, v in res.items()}, open("review/r2_results.json", "w"), indent=1)
print("t=%.1f" % (time.time() - t0))
