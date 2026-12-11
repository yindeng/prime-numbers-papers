"""Exp 658: weights w(m) = rho(m) C_m / m of the Bateman-Horn cofactor model and the constant
K = lim (sum_{m<=M} w(m) - ln M).  C_m = A prod_{q|m} c_q, c_2 = 2, c_q = (1-1/q)/(1-2/q) (q = 1 mod 4).
Usage: kconst658.py MMAX [OUT.npy] -> prints partial K(M) at decades; with OUT.npy also saves the cumulative W(m), m <= MMAX
(nothing else reads it; ana658.py recomputes the weights)."""
import sys, math, numpy as np
A = 1.3728134628
MM = int(sys.argv[1])
g = np.ones(MM + 1)          # multiplicative rho(m) prod c_q
spf = np.zeros(MM + 1, np.int64)
for i in range(2, MM + 1):
    if spf[i] == 0:
        spf[i::i][spf[i::i] == 0] = i
m = np.arange(MM + 1)
rest = m.copy(); g[0] = 0
# compute g via smallest prime factor recursion
val = np.ones(MM + 1)
for i in range(2, MM + 1):
    q = spf[i]; j = i // q
    if j % q == 0:  # q^2 | i
        val[i] = val[j] if q % 4 == 1 else 0.0  # rho(q^e) = rho(q) for q = 1 mod 4; 0 for q = 2 (e >= 2)
    else:
        if q == 2: f = 1 * 2.0
        elif q % 4 == 3: f = 0.0
        else: f = 2 * (1 - 1 / q) / (1 - 2 / q)
        val[i] = val[j] * f
w = A * val[1:] / m[1:]
W = np.cumsum(w)
for e in range(1, int(math.log10(MM)) + 1):
    M = 10**e; print(f"M = 1e{e}: sum w = {W[M-1]:.6f}; K(M) = sum - ln M = {W[M-1] - math.log(M):+.6f}")
if len(sys.argv) > 2: np.save(sys.argv[2], W)
