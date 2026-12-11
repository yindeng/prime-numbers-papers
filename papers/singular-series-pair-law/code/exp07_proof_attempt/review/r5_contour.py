"""Residues at s=0 for D={0,2}, h0=0 and h0=2, by a contour integral of the Euler product of Theorem 3(1),
taken literally:  Z(s) = zeta(s) * prod_p [1 + (g_p-1)(p^{1-s}-1)/(p-1)].
No use is made of part (4) or of any series expansion.  Gives Q_0(L), Q_2 and K independently."""
import sys, json, time
import numpy as np
import mpmath as mp
from common import primes_upto

mp.mp.dps = 25
t0 = time.time()
X = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**8
P = primes_upto(X).astype(np.float64)
lnP = np.log(P)
r, N = 0.05, 16
C = json.load(open("review/consts.json"))
S = 2 * C["C2"]


def gm1(h0, p):
    """g_p - 1 for p>=5 (numpy or mp), without cancellation."""
    if h0 == 0:
        return 2 / (p - 2)                 # p/(p-2) - 1
    return (p - 4) / (p - 2) ** 2          # p(p-3)/(p-2)^2 - 1


def small_g(h0):
    # gamma_p(h0) for p=2,3 straight from the definition
    out = {}
    for p in (2, 3):
        D = {0, 2}
        nu = len({d % p for d in D}); nu2 = len({d % p for d in D} | {(d + h0) % p for d in D})
        out[p] = (1 - nu2 / p) / (1 - nu / p) ** 2
    return out


def Zreg(h0, m, s):
    """prod_p local_p(s) (1-p^{-1-s})^m  = E_{h0}(s)."""
    sg = small_g(h0)
    val = 1.0 + 0j
    for p in (2, 3):
        val *= (1 + (sg[p] - 1) * (p ** (1 - s) - 1) / (p - 1)) * (1 - p ** (-1 - s)) ** m
    p = P[2:]; lp = lnP[2:]
    x = np.exp(-s * lp)                                 # p^{-s}
    lg = np.log1p(gm1(h0, p) * (p * x - 1) / (p - 1)) + m * np.log1p(-x / p)
    tot = complex(np.sum(lg))
    sm = mp.mpc(s)
    def F(t):
        xx = t ** (-sm)
        return mp.log1p(gm1(h0, t) * (t * xx - 1) / (t - 1)) + m * mp.log1p(-xx / t)
    lx = mp.log(X)
    tail = mp.quad(lambda u: F(mp.e ** u) * mp.e ** u / u, [lx, lx + 2, lx + 6, lx + 15, lx + 40, lx + 120])
    return val * np.exp(tot + complex(tail))


res = {}
for h0, m in ((0, 2), (2, 1)):
    co = {j: 0j for j in (-3, -2, -1)}
    for k in range(N):
        s = r * np.exp(2j * np.pi * k / N)
        E = Zreg(h0, m, s)
        Gs = 2 * complex(mp.zeta(s)) * complex(mp.zeta(1 + s)) ** m * E / (s * (s + 1))
        for j in co:
            co[j] += Gs * s ** (-j) / N
    res[h0] = {j: co[j] for j in co}
    print("h0=%d: Laurent coefficients of 2Z/(s(s+1)):" % h0, {j: "%.12f%+.1ej" % (v.real, v.imag) for j, v in co.items()}, "t=%.1f" % (time.time() - t0), flush=True)

a3, a2, a1 = (res[0][j].real for j in (-3, -2, -1))
print("h0=0:  -S*G_-3 = %.12f (claim 1)   -S*G_-2 = %.12f (claim c=%.12f)   -S*G_-1 = %.12f (my series K0=%.12f)" % (-S * a3, -S * a2, C["c"], -S * a1, C["K0"]))
q2 = res[2][-1].real
print("h0=2:  G_-3=%.2e G_-2=%.2e (should vanish: z=m=1)   Q_2 = G_-1 = %.12f  (closed form -ln3*Pi2 = %.12f)" % (abs(res[2][-3]), abs(res[2][-2]), q2, -np.log(3) * C["Pi2"]))
Kres = -S * (a1 + 2 * q2)
print("K from residues = %.10f     K from closed form = %.10f    diff = %.2e" % (Kres, C["K"], Kres - C["K"]))
json.dump(dict(X=X, G0=[a3, a2, a1], Q2=q2, Kres=Kres), open("review/r5_results.json", "w"), indent=1)
print("t=%.1f" % (time.time() - t0))
