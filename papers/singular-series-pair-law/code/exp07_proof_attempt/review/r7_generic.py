"""Generic test of Theorem 3 (1)-(4) for several (D, h0): model sums by sieve from the definition in 3.2,
Q_{h0} from a contour integral of the literal Euler product.  Referee's own code."""
import sys, json, time, math
import numpy as np, mpmath as mp
from common import primes_upto

mp.mp.dps = 25
t0 = time.time()
X = 10**7
P = primes_upto(X); Pf = P.astype(float); lnP = np.log(Pf)


def nu(p, E):
    return len({e % p for e in E})


def setup(D, h0):
    D = tuple(D); k = len(D)
    U = set(D) | {d + h0 for d in D}
    m = len(set(D) & {d + h0 for d in D})
    diam = max(U) - min(U)
    nsmall = int(np.searchsorted(P, max(diam, k + 2) + 1))   # primes <= max(diam,k+2): brute force (gbar_p can vanish at p=k+1)
    g_small = [(1 - nu(int(p), U) / int(p)) / (1 - nu(int(p), D) / int(p)) ** 2 for p in P[:nsmall]]
    z = sum(1 for g in g_small if abs(g) < 1e-14)
    gm1_big = lambda p: (m * p - k * k) / (p - k) ** 2     # g_p - 1 for p > diam
    return dict(D=D, h0=h0, k=k, m=m, z=z, ns=nsmall, gs=g_small, gm1=gm1_big, U=U)


def E_of_s(c, s):
    m = c["m"]; ns = c["ns"]
    val = 1 + 0j
    for j in range(ns):
        p = float(P[j])
        val *= (1 + (c["gs"][j] - 1) * (p ** (1 - s) - 1) / (p - 1)) * (1 - p ** (-1 - s)) ** m
    p = Pf[ns:]; x = np.exp(-s * lnP[ns:])
    tot = complex(np.sum(np.log1p(c["gm1"](p) * (p * x - 1) / (p - 1)) + m * np.log1p(-x / p)))
    sm = mp.mpc(s)
    F = lambda t: mp.log1p(c["gm1"](t) * (t * t ** (-sm) - 1) / (t - 1)) + m * mp.log1p(-t ** (-sm) / t)
    lx = mp.log(X)
    tl = complex(mp.quad(lambda u: F(mp.e ** u) * mp.e ** u / u, [lx, lx + 2, lx + 6, lx + 15, lx + 40, lx + 120]))
    return val * np.exp(tot + tl)


def laurent(c, r=0.1, N=32):
    m = c["m"]
    co = {j: 0j for j in range(-(m + 1), 1)}
    for kk in range(N // 2 + 1):                        # conjugate symmetry
        s = r * np.exp(2j * np.pi * kk / N)
        Gs = 2 * complex(mp.zeta(s)) * complex(mp.zeta(1 + s)) ** m * E_of_s(c, s) / (s * (s + 1))
        wgt = 1 if kk in (0, N // 2) else 2
        for j in co:
            co[j] += wgt * (Gs * s ** (-j)).real / N
    return {j: v.real for j, v in co.items()}            # Q(L) = sum_{j<=-1} co[j] L^{-j-1}/(-j-1)!


def Qpoly(co, L):
    return sum(co[j] * L ** (-j - 1) / math.factorial(-j - 1) for j in co if j <= -1)


def model_sum(c, Hs):
    """sum_{|h|<H, h != h0} (1-|h|/H)(M_{h0}(h)-1) from the definition."""
    h0 = c["h0"]; Hmax = max(Hs); N = Hmax + abs(h0) + 2
    ns = c["ns"]
    # prod over all p of gbar (zeros handled separately)
    f = np.ones(N + 1)
    const = 1.0
    for j in range(ns):
        p = int(P[j]); g = c["gs"][j]; gb = (p - g) / (p - 1)
        loc = np.full(N + 1, gb); loc[0::p] = g
        f *= loc
    p = Pf[ns:]
    gm1 = c["gm1"](p)
    lngb = float(np.sum(np.log1p(-gm1 / (p - 1))))
    lx = mp.log(X)
    lngb += float(mp.quad(lambda u: mp.log1p(-c["gm1"](mp.e ** u) / (mp.e ** u - 1)) * mp.e ** u / u, [lx, lx + 2, lx + 6, lx + 15, lx + 40, lx + 120]))
    f *= math.exp(lngb)
    for j in range(ns, len(P)):
        pj = int(P[j])
        if pj > N: break
        g1 = c["gm1"](pj); g = 1 + g1; gb = 1 - g1 / (pj - 1)
        f[0::pj] *= g / gb
    out = {}
    for H in Hs:
        h = np.arange(-(H - 1), H); h = h[h != h0]
        out[H] = float(np.sum((1 - np.abs(h) / H) * (f[np.abs(h - h0)] - 1)))
    return out


def sing(E):
    E = tuple(E); k = len(E)
    nuv = np.array([nu(int(p), E) for p in P[:200]] + [k] * (len(P) - 200), dtype=float)
    v = float(np.sum(np.log1p(-nuv / Pf) - k * np.log1p(-1 / Pf)))
    lx = mp.log(X)
    v += float(mp.quad(lambda u: (mp.log1p(-k / mp.e ** u) - k * mp.log1p(-1 / mp.e ** u)) * mp.e ** u / u, [lx, lx + 2, lx + 6, lx + 15, lx + 40, lx + 120]))
    return math.exp(v) if min(nuv[:200] - Pf[:200]) < 0 and all(nuv[:200] < Pf[:200]) else 0.0


cases = [((0, 2), 0), ((0, 2), 2), ((0, 6), 0), ((0, 6), 6), ((0, 2, 6), 0), ((0, 2, 6), 2), ((0, 2, 6), 6), ((0, 4, 6), -4)]
Hs = (10**4, 10**5, 10**6)
res = []
for D, h0 in cases:
    c = setup(D, h0)
    co = laurent(c)
    ms = model_sum(c, Hs)
    SD = sing(D); SU = sing(sorted(c["U"]))
    k, m, z = c["k"], c["m"], c["z"]
    print("\nD=%s h0=%d  k=%d m=%d z=%d   S(D)=%.9f  S(D u D+h0)=%.9f" % (D, h0, k, m, z, SD, SU))
    print("  Laurent coeffs (j: G_j):", {j: "%.9f" % v for j, v in co.items() if j <= -1})
    top = co[-(m + 1)]
    print("  top coefficient G_-(m+1) = %.9f ; claim (3) for z=0: -S(DuD+h0)/S(D)^2 = %.9f" % (top, -SU / SD**2 if SD else float('nan')))
    if h0 == 0:
        cc = k * mp.euler + mp.log(2 * mp.pi) - 1 + sum((k - nu(int(p), D)) * math.log(int(p)) / (int(p) - 1) for p in P[:50])
        print("  -S*G_-(k+1) = %.9f (claim 1)   -S*G_-k = %.9f  (claim (4): %.9f)" % (-SD * co[-(k + 1)], -SD * co[-k], cc))
    for H in Hs:
        Q = Qpoly(co, math.log(H))
        print("  H=%8d  LHS=%+.8f   1+Q(lnH)=%+.8f   diff=%+.3e" % (H, ms[H], 1 + Q, ms[H] - 1 - Q))
        res.append(dict(D=D, h0=h0, H=H, lhs=ms[H], rhs=1 + Q, diff=ms[H] - 1 - Q))
    print("  t=%.1f" % (time.time() - t0), flush=True)
json.dump(res, open("review/r7_results.json", "w"), indent=1)
