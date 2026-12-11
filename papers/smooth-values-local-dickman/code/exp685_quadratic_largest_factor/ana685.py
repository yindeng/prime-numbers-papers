"""Exp 685 analysis (adapted from exp 658's ana658.py for f(n) = n^2+n+1). Usage: ana658.py FILE NLO NHI [NG = 4000]
Models for P(P+(f(n)) > n^a), a >= 1 (then at most one prime factor exceeds n^a, and P+ > n^a iff the
cofactor m = f(n)/P+ is < f(n)/n^a):
 U  (uniform roots): ln( ln f(n) / (a ln n) ).
 BH (cofactor sum):  sum_{m < f/n^a} w(m) / ln(f/m),  w(m) = A g(m) / m, g multiplicative: g(3) = 3/2, g(9) = 0,
     g(q^e) = 2 c_q = 2(1-1/q)/(1-2/q) for q = 1 mod 3, 0 for q = 2 or q = 2 mod 3; A = 2.2414655071 (k685.py).
     Explicit for m <= 1e6; beyond, sum_{m<=M} w(m) = ln M + K (K = 1.8318952, k685.py), i.e. the tail adds
     ln((l - ln 1e6)/(l - ln M)), l = ln f(n). For large M, BH = U + K/ln f(n).
Expected counts are sums over a grid of NG evenly spaced n (scaled to the full count)."""
import sys, math, numpy as np
f, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); NG = int(sys.argv[4]) if len(sys.argv) > 4 else 4000
H = {}; G = 0; M = {}
for l in open(f):
    t = l.split()
    if not t or t[0] == '#': continue
    if t[0] == 'H': H[int(t[1])] = int(t[2])
    elif t[0] == 'G': G = int(t[1])
    elif t[0] == 'M': M[int(t[1])] = int(t[2])
A, K, M0 = 2.2414655071, 1.8318952, 10**6
# w(m), m <= M0
val = np.ones(M0 + 1); spf = np.zeros(M0 + 1, np.int64)
for i in range(2, M0 + 1):
    if spf[i] == 0: spf[i::i][spf[i::i] == 0] = i
for i in range(2, M0 + 1):
    q = spf[i]; j = i // q
    if j % q == 0: val[i] = val[j] if q % 3 == 1 else 0.0
    else: val[i] = val[j] * (0.0 if (q == 2 or q % 3 == 2) else 1.5 if q == 3 else 2 * (1 - 1/q) / (1 - 2/q))
ms = np.arange(1, M0 + 1); w = A * val[1:] / ms; lm = np.log(ms)
nz = w > 0; ms, w, lm = ms[nz], w[nz], lm[nz]
N = hi - lo + 1
ng = np.linspace(lo, hi, NG); ell = np.log(ng * ng + ng + 1); ln_n = np.log(ng)
def bh_tail(a):  # P(P+ > n^a) under BH, per grid n
    out = np.empty(NG)
    for i in range(NG):
        Mc = math.exp(ell[i] - a * ln_n[i])          # cofactor m < Mc
        k = np.searchsorted(ms, Mc, side='left')        # m < Mc
        s = (w[:k] / (ell[i] - lm[:k])).sum()
        if Mc > M0: s += math.log((ell[i] - math.log(M0)) / (ell[i] - math.log(Mc)))
        out[i] = s
    return out
def u_tail(a): return np.log(ell / (a * ln_n))
scale = N / NG
z = lambda o, e: (o - e) / math.sqrt(e * (1 - e / N))
eU, eB = u_tail(1.0).sum() * scale, bh_tail(1.0).sum() * scale
print(f"n in [{lo}, {hi}] ({N} values; model grid {NG})")
print(f"G = #(P+ > n): observed {G} ({G/N:.6f});  U {eU:.0f} ({eU/N:.6f}, z {z(G,eU):+.1f});  BH {eB:.0f} ({eB/N:.6f}, z {z(G,eB):+.2f})")
edges = [1 + 0.1 * j for j in range(11)]
TB = {a: bh_tail(a).sum() * scale for a in edges[:-1]}; TU = {a: u_tail(a).sum() * scale for a in edges[:-1]}
TB[2.0] = TU[2.0] = 0.0
chiB = chiU = 0
print("a-bin       observed        U   z_U         BH   z_BH")
for a1, a2 in zip(edges[:-1], edges[1:]):
    o = sum(H.get(b, 0) for b in range(int(round(a1 / 0.0005)), int(round(a2 / 0.0005)) if a2 < 2 else 4001))
    eu, eb = TU[a1] - TU[a2], TB[a1] - TB[a2]
    zu, zb = z(o, eu), z(o, eb); chiU += zu * zu; chiB += zb * zb
    print(f"[{a1:.1f},{a2:.1f}{')' if a2 < 2 else ']'} {o:10d} {eu:10.0f} {zu:+6.1f} {eb:10.0f} {zb:+6.2f}")
print(f"chi^2 over 10 a-bins: U {chiU:.1f}, BH {chiB:.1f}")
# cofactor table vs BH
ws = dict(zip(ms.tolist(), w.tolist())); chi = 0; nb = 0; so = se = 0
for m in range(1, 2001):
    if m not in ws: continue
    e = ws[m] * (1 / (ell - math.log(m))).sum() * scale; o = M.get(m, 0)
    chi += (o - e) ** 2 / e; nb += 1; so += o; se += e
    if m <= 10: print(f"  cofactor m={m}: observed {o}, BH {e:.0f} ({(o-e)/math.sqrt(e):+.2f})")
print(f"cofactor m <= 2000 ({nb} admissible m): observed {so}, BH {se:.0f} (z {(so-se)/math.sqrt(se):+.2f}); chi^2 {chi:.1f} on {nb}")
