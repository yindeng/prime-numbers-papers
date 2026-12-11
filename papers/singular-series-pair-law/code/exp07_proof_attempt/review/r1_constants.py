"""Closed-form constants for D={0,2}: twin constant C2, products, K from my own derivation.
Direct sums over primes <= X in float64 plus integral tails."""
import sys, time, json
import numpy as np
import mpmath as mp
from common import primes_upto, tail_sum

mp.mp.dps = 30
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
t0 = time.time()
P = primes_upto(X)
print("primes", len(P), "to", X, "t=%.1f" % (time.time() - t0))
p = P.astype(np.float64)
p3 = p[1:]   # p>=3
p5 = p[2:]   # p>=5


def logprod(x, F):
    # product of (1 - x_p); x given as float array (computed without cancellation)
    return float(np.sum(np.log1p(-x))) + float(tail_sum(lambda t: mp.log1p(-F(t)), X))


# twin prime constant C2 = prod_{p>=3} (1 - 1/(p-1)^2)
lnC2 = logprod(1 / (p3 - 1) ** 2, lambda t: 1 / (t - 1) ** 2)
C2 = np.exp(lnC2)
print("C2 =", repr(C2), " (reference 0.6601618158468696)")

# generic product G = prod_{p>=5} (1-4/(p-2)^2)
G = np.exp(logprod(4 / (p5 - 2) ** 2, lambda t: 4 / (t - 2) ** 2))
# prod_{p>=5} (1-1/(p-2)^2)
Pi2 = np.exp(logprod(1 / (p5 - 2) ** 2, lambda t: 1 / (t - 2) ** 2))
# prod of gbar for M_0: gbar = 1 - 2/((p-2)(p-1))
GB0 = np.exp(logprod(2 / ((p5 - 2) * (p5 - 1)), lambda t: 2 / ((t - 2) * (t - 1))))
# prod of gbar for M_2: gbar = p (p^2-5p+7)/((p-2)^2 (p-1))
# = 1 - (p-4)/((p-2)^2 (p-1))
gb2x = lambda t: (t - 4) / ((t - 2) ** 2 * (t - 1))
GB2 = np.exp(logprod(gb2x(p5), gb2x))
# sum_{p>=3} ln^2 p/(p-1)^2
S2 = float(np.sum(np.log(p3) ** 2 / (p3 - 1) ** 2)) + float(tail_sum(lambda t: mp.log(t) ** 2 / (t - 1) ** 2, X))
print("G   =", repr(G))
print("Pi2 =", repr(Pi2))
print("GB0 =", repr(GB0))
print("GB2 =", repr(GB2))
print("S2  = sum_{p>=3} ln^2p/(p-1)^2 =", repr(S2))
# consistency: S(D)=2 C2; also S({0,2})^2 * G * (2*3 factor): s_D average etc.

g = mp.euler
g1 = mp.stieltjes(1)
z2 = mp.zeta(0, derivative=2)
l2pi = mp.log(2 * mp.pi)
ln2 = mp.log(2)
lin = [l2pi, 2 * g, ln2, mp.mpf(-1)]
e2 = sum(lin[i] * lin[j] for i in range(4) for j in range(i + 1, 4))
c1 = sum(lin)
K0 = 1 - z2 + g * g - 2 * g1 - mp.mpf(3) / 2 * ln2 ** 2 - 3 * S2 + e2
Kc = 4 * C2 * mp.log(3) * Pi2
K = K0 + Kc
print("gamma_1 =", g1, " zeta''(0) =", z2)
print("c (coefficient of L) = 2g+ln4pi-1 =", c1)
print("K0 (h0=0 part)       =", K0)
print("Kcusp (h0=+-2 part)  =", Kc)
print("K = K0 + Kcusp       =", K)
json.dump(dict(X=X, C2=float(C2), G=float(G), Pi2=float(Pi2), GB0=float(GB0), GB2=float(GB2), S2=float(S2),
               c=float(c1), K0=float(K0), Kc=float(Kc), K=float(K)), open("review/consts.json", "w"), indent=1)
print("t=%.1f" % (time.time() - t0))
