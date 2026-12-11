"""(c) The polynomials Q_x, Q_D of Proposition md:prop:poly.

Three independent evaluations are compared:
  A. the closed forms of the proposition (common.closed_forms);
  B. a numerical residue: 2 Res_{s=0} Z_x(s) e^{Ls}/(s(s+1)), Z_x = zeta(s) zeta(s+1)^m G_x(s), computed by
     the trapezoidal rule on a circle |s| = r, with G_x from its Euler product (p <= PB, tail by integral);
  C. the values stored by experiment 7 (../exp07_proof_attempt/cusp_cache.json, produced by cusp.py).
"""
import json, sys
import numpy as np
import mpmath as mp
from common import *

PB = 10 ** 7
NODES = 32
RAD = 0.1


def G_on_circle(d, x):
    """values of G_x(s) at s = RAD*exp(2 pi i j/NODES)."""
    m = m_of(x)
    ps = primes_upto(PB)
    ss = RAD * np.exp(2j * np.pi * np.arange(NODES) / NODES)
    out = np.empty(NODES, dtype=complex)
    pf = ps.astype(np.float64)
    g = np.array([gcusp(int(p), d, x) for p in ps[:2000]])
    big = pf[2000:]
    assert big[0] > abs(d)
    gb = big / (big - 2) if x == 0 else big * (big - 3) / (big - 2) ** 2
    g = np.concatenate([g, gb])
    lp = np.log(pf)
    LP = mp.log(PB)
    for j, s in enumerate(ss):
        z = np.exp(-s * lp)                       # p^{-s}
        loc = (1 + (g - 1) * (pf * z - 1) / (pf - 1)) * (1 - z / pf) ** m
        val = np.prod(loc[:50]) * np.exp(np.sum(np.log(loc[50:])))
        sm = mp.mpc(s)
        # tail p > PB: log(local factor) = (c0 + c1 z + c2 z^2)/p^2 + O(p^-3 |z|^3),  z = p^{-s};
        # sum_{p>PB} p^{-a} ~ int_PB^oo t^{-a} dt/ln t = E_1((a-1) ln PB).
        if x == 0:
            # local factor = (p-1)^2/(p(p-2)) * (1+t)^2 (1-2t),  t = (1-z)/(p-1):  log = (1 - 3(1-z)^2)/p^2 + ...
            tail = mp.e1(LP) - 3 * (mp.e1(LP) - 2 * mp.e1((1 + sm) * LP) + mp.e1((1 + 2 * sm) * LP))
        else:
            tail = mp.e1((1 + sm) * LP) - mp.e1(LP) - mp.e1((1 + 2 * sm) * LP)
        out[j] = val * complex(mp.exp(tail))
    return ss, out


def Q_residue(d, x):
    """coefficients [q0, q1, q2] of Q_x(L) = q0 + q1 L + q2 L^2 by numerical residue."""
    m = m_of(x)
    ss, G = G_on_circle(d, x)
    Phi = np.array([complex(mp.zeta(mp.mpc(s)) * mp.zeta(1 + mp.mpc(s)) ** m) for s in ss]) * G / (ss * (ss + 1))
    # Laurent coefficients c_k = (1/N) sum Phi(s_j) s_j^{-k};   Q_x(L) = 2 sum_j c_{-1-j} L^j / j!
    q = []
    for j in range(3):
        k = -1 - j
        ck = np.mean(Phi * ss ** (-k))
        q.append(2 * ck.real / [1, 1, 2][j])
    chk = abs(np.mean(Phi * ss ** 4))            # c_{-4} must vanish (pole order <= 3)
    return q, chk


cache = json.load(open(__import__("os").path.join(__import__("os").path.dirname(__import__("os").path.abspath(__file__)), "../../../exp07_proof_attempt/cusp_cache.json")))
worst_B = worst_C = 0.0
print("d    S(D)            c_D             K_D           | leading coeff check | max|A-B|   max|A-C|")
rows = []
for d in [2, 4, 6, 8, 10, 12, 14, 30]:
    cf = closed_forms(d)
    S = cf["S"]
    A = {0: [-cf["K0"] / S, -cf["c0"] / S, -1 / (2 * S)], d: [-cf["K1"] / S, -cf["c1"] / S, 0]}
    dB = 0.0
    for x in (0, d):
        q, chk = Q_residue(d, x)
        dB = max(dB, max(abs(float(A[x][j]) - q[j]) for j in range(3)), chk)
    dC = float("nan")
    key = "0,%d" % d
    if key in cache:
        e = cache[key]
        dC = abs(float(mp.mpf(e["S"]) - S))
        for x in (0, d, -d):
            pol = [mp.mpf(v) for v in e["polys"][str(x)]] + [mp.mpf(0)] * 3
            ax = A[abs(x)]
            dC = max(dC, max(abs(float(pol[j] - ax[j])) for j in range(3)))
        worst_C = max(worst_C, dC)
    worst_B = max(worst_B, dB)
    print("%-3d  %.10f  %.10f  %.10f |  -S*Q_D[L^2] = 1/2    |  %.1e    %.1e" % (d, S, cf["cD"], cf["KD"], dB, dC))
    rows.append((d, S, cf))
print()
print("cusp polynomials (closed forms):   -S(D) Q_0(L) = L^2/2 + c0 L + K0,   -S(D) Q_{+-d}(L) = c1 L + K1")
for d, S, cf in rows:
    print("d=%-3d c0=%.10f K0=%.10f c1=%.10f K1=%.10f  Pi_d=%.10f" % (d, cf["c0"], cf["K0"], cf["c1"], cf["K1"], cf["Pi"]))
print()
print("twins: c_D - (2 gamma + ln 4pi - 1) = %.2e ;  K_D = %.9f (experiment 7: 2.937674)" %
      (float(closed_forms(2)["cD"] - (2 * mp.euler + mp.log(4 * mp.pi) - 1)), float(closed_forms(2)["KD"])))
print("zeta''(0) = %.12f, gamma_1 = %.12f" % (float(mp.diff(mp.zeta, 0, 2)), float(mp.stieltjes(1))))
print("max |closed form - numerical residue| = %.2e ; max |closed form - cusp.py cache| = %.2e" % (worst_B, worst_C))
assert worst_B < 2e-9 and worst_C < 2e-9
print("PASS")
