"""Exp 694 (from exp 690's k690.py, generalised to f(n) = a n^2 + b n + c): constants of the Bateman-Horn cofactor model (exp 659 recipe),
plus the second Laurent coefficient that gives the 1/ln^2 f term of the largest-factor share.
F(s) = sum_m w(m) m^(-s), w(m) = A g(m)/m, g(q^e) = q^e P(q^e || f(n)) / P(q not| f(n)) (multiplicative).
F(s) = A zeta(1+s) L(1+s, chi_D) H(s) = 1/s + K + c s + O(s^2),  G(s) = ln(s F(s)):
  K = G'(0) = gamma + L'/L(1) + H'/H(0);  c = (K^2 + G''(0))/2;  a2 (coefficient of s^2) = K^3/6 + K G''/2 + G'''/6,
  G''(0) = (ln s zeta(1+s))''(0) + (ln L)''(1) + (ln H)''(0).
Share (derived in the note): P(P+ > n) = ln(ln f/ln n) + K/ln f - c/ln^2 f + 2 a2/ln^3 f - ... (asymptotic).
usage: k694.py a b c PMAX [MSUM]   (MSUM: direct partial sums of K(M) and c(M) as a check)"""
import sys, math, numpy as np, mpmath as mp
from sympy import jacobi_symbol, isprime, factorint
aa, b, cc, P = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(float(sys.argv[4]))
D = b * b - 4 * aa * cc; aD = abs(D)
f = lambda n: aa * n * n + b * n + cc
# chi_D table by residue mod |D| (D fundamental), from one odd prime per class
chi = {}
for r in range(aD):
    if math.gcd(r, aD) != 1: chi[r] = 0; continue
    q = r
    while not (isprime(q) and q % 2 == 1 and D % q != 0): q += aD
    chi[r] = jacobi_symbol(D % q, q)
small = sorted(set(factorint(2 * aa * aD).keys()))
def gsmall(q, E=10):
    """g(q^e), e = 0..E, by counting n mod q^(E+1)."""
    Mod = q ** (E + 1); cnt = [0] * (E + 2)
    for n in range(Mod):
        v = f(n) % Mod; e = 0
        while e <= E and v % q == 0: v //= q; e += 1
        cnt[e] += 1
    p0 = cnt[0] / Mod
    return [q ** e * (cnt[e] / Mod) / p0 for e in range(E + 1)]
gS = {q: gsmall(q) for q in small}
mp.mp.dps = 30
def lnh_small(q, s):  # ln h_q(s) for q | 2D
    x = mp.power(q, -1 - s); S = sum(mp.mpf(g) * x ** e for e, g in enumerate(gS[q]))
    return mp.log(S * (1 - x) * (1 - chi[q % aD] * x))
# generic primes: h = product of (1 + a_i x); split: (1-x)(1 + q/(q-2) x); inert: (1-x)(1+x)
s_ = np.ones(P + 1, bool); s_[:2] = False
for i in range(2, int(P ** 0.5) + 1):
    if s_[i]: s_[i * i::i] = False
ps = np.nonzero(s_)[0]; ps = ps[~np.isin(ps, small)]
ch = np.array([chi[r] for r in range(aD)])[ps % aD]
q = ps.astype(np.float64); x = 1 / q; lq = np.log(q)
lnH = d1 = d2 = d3 = 0.0
for a in (np.full_like(x, -1.0), np.where(ch == 1, q / (q - 2), 1.0)):
    ax = a * x
    lnH += np.log1p(ax).sum(); d1 += (-lq * ax / (1 + ax)).sum(); d2 += (lq * lq * ax / (1 + ax) ** 2).sum(); d3 += (-lq ** 3 * ax * (1 - ax) / (1 + ax) ** 3).sum()
for qq in small:
    lnH += float(lnh_small(qq, 0)); d1 += float(mp.diff(lambda s: lnh_small(qq, s), 0))
    d2 += float(mp.diff(lambda s: lnh_small(qq, s), 0, 2)); d3 += float(mp.diff(lambda s: lnh_small(qq, s), 0, 3))
H0 = math.exp(lnH)
chil = [chi[r] for r in range(aD)]
def L(t): return mp.dirichlet(t, chil)
L1 = L(1); lnL = lambda t: mp.log(L(t))
dL = float(mp.diff(lnL, 1)); d2L = float(mp.diff(lnL, 1, 2))
sz = lambda s: 1 + sum((-1) ** k * mp.stieltjes(k) * s ** (k + 1) / mp.factorial(k) for k in range(6))
tz = mp.taylor(lambda s: mp.log(sz(s)), 0, 3); zz = float(2 * tz[2]); zz3 = float(6 * tz[3])
d3L = float(mp.diff(lnL, 1, 3))
A = 1 / (float(L1) * H0); K = float(mp.euler) + dL + d1
G2 = zz + d2L + d2; c = (K * K + G2) / 2
G3 = zz3 + d3L + d3; a2 = K ** 3 / 6 + K * G2 / 2 + G3 / 6
print(f"f = {aa} n^2 + {b} n + {cc}, D = {D}; primes < {P:.0e}; small primes {small}: g = " +
      "; ".join(f"{qq}: " + ", ".join(f"{g:.4f}" for g in gS[qq][:4]) for qq in small))
print(f"L(1) = {float(L1):.10f}  L'/L(1) = {dL:.10f}  (ln L)''(1) = {d2L:.10f}")
print(f"H(0) = {H0:.12f}  H'/H(0) = {d1:.10f}  (ln H)''(0) = {d2:.10f}  (ln s zeta)''(0) = {zz:.10f}")
print(f"A = {A:.10f}   K = {K:.8f}   G''(0) = {G2:.8f}   c = {c:.8f}   G'''(0) = {G3:.6f}   a2 = {a2:.6f}")
if len(sys.argv) > 5:
    MM = int(float(sys.argv[5])); spf = np.zeros(MM + 1, np.int64)
    for i in range(2, MM + 1):
        if spf[i] == 0: spf[i::i][spf[i::i] == 0] = i
    val = np.ones(MM + 1); ex = np.zeros(MM + 1, np.int64)
    for i in range(2, MM + 1):
        qq = int(spf[i]); j = i // qq
        e = ex[j] + 1 if j % qq == 0 else 1
        # strip q^(e-1) from val[j]
        base = j // qq ** (e - 1)
        if qq in gS: gq = gS[qq][e] if e < len(gS[qq]) else 0.0
        else: rho = 1 + chi[qq % aD]; gq = rho * (1 - 1 / qq) / (1 - rho / qq) if rho else 0.0
        val[i] = val[base] * gq; ex[i] = e
    m = np.arange(1, MM + 1); w = A * val[1:] / m; lm = np.log(m)
    W = np.cumsum(w); WL = np.cumsum(w * lm)
    for e in range(3, int(math.log10(MM)) + 1):
        M = 10 ** e; lM = math.log(M)
        KM = W[M - 1] - lM; cM = W[M - 1] * lM - WL[M - 1] - lM * lM / 2 - K * lM
        a2M = (W[M - 1] * lM * lM - 2 * lM * WL[M - 1] + np.cumsum(w * lm * lm)[M - 1]) / 2 - lM ** 3 / 6 - K * lM * lM / 2 - c * lM
        print(f"  M = 1e{e}: K(M) = {KM:+.6f}   c(M) = {cM:+.6f}   a2(M) = {a2M:+.6f}")
