"""Exp 694 analysis (exp 690's ana690.py generalised to f(n) = a n^2 + b n + c). usage: ana694.py FILE a b c NLO NHI [NG]   (FILE "-": model predictions only)
Constants A, K, c, a2 are read from consts694.txt (k694.py, primes < 1e8).
Models for the share of n with P+(f(n)) > n^a (a >= 1):
 U  : ln(ln f / (a ln n)).
 BH : sum_{m < f/n^a} w(m)/ln(f/m), w(m) = A g(m)/m explicit for m <= 1e6, tail beyond by sum w = ln M + K.
 S1 : U + K/l;  S2 : S1 - c/l^2;  S3 : S2 + 2 a2/l^3   (l = ln f(n); asymptotic series of BH at a = 1).
Exp 694 addition (found in calibration): when f/n^a > sqrt(f) (leading coefficient > 1, a near 1), a cofactor m in
(sqrt f, f/n^a) can itself be a prime larger than f/m, so BH counts f = q P (both primes > n^a) twice. Removing the
m whose largest prime factor exceeds f/m (only primes m, for a < 2) subtracts, by the prime ideal theorem,
 Delta(a) = (A/l) ln( ln(f/n^a) / (a ln n) )   when f/n^a > sqrt f, else 0;  about 2 A ln(lead)/l^2 at a = 1.
 BHc = BH - Delta;  S2c = S2 - Delta;  S3c = S3 - Delta.
Expected counts are sums over a grid of NG evenly spaced n (scaled to the full count)."""
import sys, math, re, numpy as np
fn, aa, b, cc, lo, hi = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
NG = int(sys.argv[7]) if len(sys.argv) > 7 else 20000
cons = {}; cur = None
for l in open(__file__.rsplit('/', 1)[0] + '/consts694.txt' if '/' in __file__ else 'consts694.txt'):
    m = re.match(r"f = (\d+) n\^2 \+ (-?\d+) n \+ (-?\d+)", l)
    if m: cur = (int(m.group(1)), int(m.group(2)), int(m.group(3)))
    m = re.match(r"A = (\S+)\s+K = (\S+)\s+G''\(0\) = \S+\s+c = (\S+)\s+G'''\(0\) = \S+\s+a2 = (\S+)", l)
    if m and cur: cons[cur] = tuple(float(t) for t in m.groups())
A, K, c2, a2 = cons[(aa, b, cc)]
H = {}; G = 0; M = {}
for l in (open(fn) if fn != '-' else []):
    t = l.split()
    if t[0] == 'H': H[int(t[1])] = int(t[2])
    elif t[0] == 'G': G = int(t[1])
    elif t[0] == 'M': M[int(t[1])] = int(t[2])
# g(m) for m <= M0 (same rule as k694.py)
from sympy import factorint
M0 = 10 ** 6; D = b * b - 4 * aa * cc; aD = abs(D)
f = lambda n: aa * n * n + b * n + cc
def gsmall(q, E=8):
    Mod = q ** (E + 1); cnt = [0] * (E + 2)
    for n in range(Mod):
        v = f(n) % Mod; e = 0
        while e <= E and v % q == 0: v //= q; e += 1
        cnt[e] += 1
    return [q ** e * (cnt[e] / Mod) / (cnt[0] / Mod) for e in range(E + 1)]
small = sorted(factorint(2 * aa * aD)); gS = {q: gsmall(q) for q in small}
spf = np.zeros(M0 + 1, np.int64)
for i in range(2, M0 + 1):
    if spf[i] == 0: spf[i::i][spf[i::i] == 0] = i
def rho(q): return sum(1 for r in range(q) if f(r) % q == 0)
val = np.ones(M0 + 1); ex = np.zeros(M0 + 1, np.int64); gq_cache = {}
for i in range(2, M0 + 1):
    q = int(spf[i]); j = i // q; e = ex[j] + 1 if j % q == 0 else 1; base = j // q ** (e - 1)
    if q in gS: g = gS[q][e] if e < len(gS[q]) else 0.0
    else:
        if q not in gq_cache:
            r = 1 + (1 if pow(D % q, (q - 1) // 2, q) == 1 else -1); gq_cache[q] = r * (1 - 1 / q) / (1 - r / q) if r else 0.0
        g = gq_cache[q]
    val[i] = val[base] * g; ex[i] = e
ms = np.arange(1, M0 + 1); w = A * val[1:] / ms; lm = np.log(ms)
nz = w > 0; ms, w, lm = ms[nz], w[nz], lm[nz]
N = hi - lo + 1
ng = np.linspace(lo, hi, NG); ell = np.log(aa * ng * ng + b * ng + cc); ln_n = np.log(ng)
def bh_tail(a):
    out = np.empty(NG)
    for i in range(NG):
        Mc = math.exp(ell[i] - a * ln_n[i]); k = np.searchsorted(ms, Mc, side='left')
        s = (w[:k] / (ell[i] - lm[:k])).sum()
        if Mc > M0: s += math.log((ell[i] - math.log(M0)) / (ell[i] - math.log(Mc)))
        out[i] = s
    return out
def u_tail(a): return np.log(ell / (a * ln_n))
def delta(a):
    lfa = ell - a * ln_n
    return np.where(lfa > ell / 2, (A / ell) * np.log(np.maximum(lfa, 1e-300) / (a * ln_n)), 0.0)
scale = N / NG
z = lambda o, e: (o - e) / math.sqrt(e * (1 - e / N))
u = u_tail(1.0); bh = bh_tail(1.0); s1 = u + K / ell; s2 = s1 - c2 / ell ** 2; s3 = s2 + 2 * a2 / ell ** 3
d1 = delta(1.0); bhc = bh - d1; s2c = s2 - d1; s3c = s3 - d1
print(f"f = {aa} n^2 + {b} n + {cc}; n in [{lo}, {hi}] ({N} values; grid {NG}); A {A}, K {K}, c {c2}, a2 {a2}")
print(f"G = #(P+ > n): observed {G} ({G/N:.6f})")
if fn == '-':
    for name, arr in (("U", u), ("S1 (K)", s1), ("S2 (K, c)", s2), ("S3 (K, c, a2)", s3), ("BH", bh), ("S2c", s2c), ("S3c", s3c), ("BHc", bhc)): print(f"  predicted {name:14s} {arr.mean():.7f}")
    print(f"  mean l {ell.mean():.4f}; K {K:.5f}; K - c/l {K - c2 / ell.mean():.5f}; BH-implied {(bh.mean() - u.mean()) * ell.mean():.5f}; "
          f"SE of K_hat for this N about {math.sqrt(bh.mean() * (1 - bh.mean()) / N) * ell.mean():.5f}")
    sys.exit()
for name, arr in (("U", u), ("S1 (K)", s1), ("S2 (K, c)", s2), ("S3 (K, c, a2)", s3), ("BH", bh), ("S2c", s2c), ("S3c", s3c), ("BHc", bhc)):
    e = arr.sum() * scale; print(f"  {name:14s} {e:14.0f} ({e/N:.7f})  z {z(G, e):+8.2f}")
Lm = ell.mean(); g = G / N; se = math.sqrt(g * (1 - g) / N) * Lm
print(f"Delta(1) mean {d1.mean():.7f} (times l^2: {(d1 * ell ** 2).mean():.4f}; 2 A ln(lead) = {2 * A * math.log(aa):.4f})")
print(f"K_hat = (G/N - mean U) * mean l = {(g - u.mean()) * Lm:.5f} +- {se:.5f}; K = {K:.5f}; "
      f"K - c/l = {K - c2 / Lm:.5f}; BH-implied {(bh.mean() - u.mean()) * Lm:.5f}")
edges = [1 + 0.1 * j for j in range(11)]
TB = {a: bh_tail(a).sum() * scale for a in edges[:-1]}; TB[2.0] = 0.0; chiB = 0
TC = {a: TB[a] - delta(a).sum() * scale for a in edges}; chiC = 0
for a1, a2_ in zip(edges[:-1], edges[1:]):
    o = sum(H.get(k, 0) for k in range(int(round(a1 / 0.0005)), int(round(a2_ / 0.0005)) if a2_ < 2 else 4001))
    eb = TB[a1] - TB[a2_]; chiB += z(o, eb) ** 2; chiC += z(o, TC[a1] - TC[a2_]) ** 2
print(f"chi^2 over 10 a-bins vs BH: {chiB:.1f};  vs BHc: {chiC:.1f}")
ws = dict(zip(ms.tolist(), w.tolist())); chi = 0; nb = 0; so = se_ = 0
for m in range(1, 2001):
    if m not in ws: continue
    e = ws[m] * (1 / (ell - math.log(m))).sum() * scale; o = M.get(m, 0)
    chi += (o - e) ** 2 / e; nb += 1; so += o; se_ += e
print(f"cofactors m <= 2000 ({nb} admissible m): observed {so}, BH {se_:.0f} (z {(so-se_)/math.sqrt(se_):+.2f}); chi^2 {chi:.1f} on {nb}")
