"""exp256: grade pred256.txt on tables256.txt (cumulative from 1e12)."""
import sys, math
from collections import defaultdict
from math import gcd
T = defaultdict(dict)
for line in open(sys.argv[1] if len(sys.argv) > 1 else 'tables256.txt'):
    if line.startswith('#') or not line.strip(): continue
    x, q, a, b, n, s1, s2 = line.split()
    T[(float(x), int(q))][(int(a), int(b))] = tuple(map(float, (n, s1, s2)))
XS = [2e12, 5e12, 1e13]
missing = [x for x in XS if not any(k[0] == x for k in T)]
if missing: print("INCOMPLETE: missing checkpoints", missing); sys.exit(1)
def cell(x, q, k, lo=None):
    c = T[(x, q)].get(k, (0, 0, 0))
    if lo is None: return c
    p = T[(lo, q)].get(k, (0, 0, 0)); return tuple(u - v for u, v in zip(c, p))
def dz(q, A, B, x, lo=None):
    (n1, s1, t1), (n2, s2, t2) = cell(x, q, A, lo), cell(x, q, B, lo)
    l1, l2 = s1/n1, s2/n2; se = math.sqrt((t1/n1 - l1*l1)/n1 + (t2/n2 - l2*l2)/n2)
    return l1 - l2, se, (l1 - l2)/se, n1
def verdict(z): return "REAL" if z >= 4 else ("NOT REAL AT THE OLD SIZE" if z < 2 else "INCONCLUSIVE / DIFFERENT")
print("Main and secondary tests on (1e12, 1e13]:")
for name, q, A, B in [("d4 (main)", 4, (1, 1), (3, 3)), ("d3", 3, (1, 1), (2, 2)), ("d12", 12, (1, 1), (11, 11))]:
    d, se, z, n = dz(q, A, B, 1e13)
    print(f"  {name}: d = {d:+.6f}  SE = {se:.6f}  z = {z:+.2f}  N = {n:.3g}  -> {verdict(z)}")
    subs = [dz(q, A, B, hi, lo) for lo, hi in [(None, 2e12), (2e12, 5e12), (5e12, 1e13)]]
    print("     sub-windows (1e12,2e12], (2e12,5e12], (5e12,1e13]: " + "  ".join(f"d={s[0]:+.5f} z={s[2]:+.2f}" for s in subs))
print("P3 (mirror of gap means, exp 255 P1 on fresh data):")
fails = []
for q in [3, 4, 5, 7, 8, 9, 11, 12, 15, 24]:
    tab = T[(1e13, q)]; cls = [a for a in range(q) if gcd(a, q) == 1]; neg = lambda a: (-a) % q
    zmax = 0
    for a in cls:
        if a == neg(a): continue
        fa = [k for k in tab if k[0] == a]; bb = [k for k in tab if k[1] == neg(a)]
        nF = sum(tab[k][0] for k in fa); nB = sum(tab[k][0] for k in bb)
        F = sum(tab[k][1] for k in fa)/nF; Bm = sum(tab[k][1] for k in bb)/nB
        var = 0.0
        for k, (n, s1, s2) in tab.items():
            w = (1/nF if k[0] == a else 0) - (1/nB if k[1] == neg(a) else 0)
            if w: var += w*w*(s2 - s1*s1/n)
        z = (F - Bm)/math.sqrt(var); zmax = max(zmax, abs(z))
        if abs(z) > 4: fails.append(f"q={q} a={a} z={z:.2f}")
    print(f"  q={q:2d}: max|z| = {zmax:.2f}")
print("  P3 PASS" if not fails else "  P3 FAIL: " + "; ".join(fails))
