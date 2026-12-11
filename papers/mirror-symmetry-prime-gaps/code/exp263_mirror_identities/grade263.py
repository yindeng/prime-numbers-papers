"""exp263: grade pred263.txt on tables263.txt.  usage: python3 grade263.py tables263.txt [x1 x2 ...]"""
import sys, math
from collections import defaultdict
from math import gcd
from scipy.stats import chi2

XS = [float(v) for v in sys.argv[2:]] or [1e10, 1e11, 1e12]
H = defaultdict(lambda: defaultdict(dict))   # H[x][q][(a,b)][g] = count
T = defaultdict(lambda: defaultdict(dict))   # T[x][q][(a,b,c)] = [N,S1,S2,Q1,Q2,P,PP]
for line in open(sys.argv[1]):
    f = line.split()
    if not f or f[0].startswith('#'): continue
    if f[0] == 'H':
        x, q, a, b, g, n = float(f[1]), int(f[2]), int(f[3]), int(f[4]), int(f[5]), float(f[6])
        H[x][q].setdefault((a, b), {})[g] = n
    elif f[0] == 'T':
        T[float(f[1])][int(f[2])][(int(f[3]), int(f[4]), int(f[5]))] = list(map(float, f[6:]))
missing = [x for x in XS if x not in H or x not in T]
if missing: print("INCOMPLETE: missing checkpoints", missing); sys.exit(1)

def rad(q): return math.prod(l for l in range(2, q + 1) if q % l == 0 and all(l % m for m in range(2, l)))
def units(q): return [a for a in range(q) if gcd(a, q) == 1]
def mirror(q, k): return tuple((-v) % q for v in reversed(k))
def translates(q, k): return [tuple((v + c) % q for v in k) for c in range(0, q, rad(q))]

def orbits(q, keys, gens):
    """union-find orbits of keys under the maps in gens (each map: key -> list of keys)."""
    par = {k: k for k in keys}
    def find(k):
        while par[k] != k: par[k] = par[par[k]]; k = par[k]
        return k
    for k in keys:
        for g in gens:
            for k2 in g(k):
                if k2 in par: par[find(k)] = find(k2)
    out = defaultdict(list)
    for k in keys: out[find(k)].append(k)
    return list(out.values())

def homog(hists, emin=20.0):
    """chi-square homogeneity of k histograms (dicts g -> count), bins merged until every expected count >= emin."""
    gs = sorted(set().union(*hists)); n = [sum(h.values()) for h in hists]; N = sum(n)
    bins, cur = [], [0.0] * len(hists)
    for g in gs:
        cur = [c + h.get(g, 0) for c, h in zip(cur, hists)]
        if sum(cur) * min(n) / N >= emin: bins.append(cur); cur = [0.0] * len(hists)
    if any(cur):
        if bins: bins[-1] = [u + v for u, v in zip(bins[-1], cur)]
        else: bins.append(cur)
    stat = 0.0
    for b in bins:
        col = sum(b)
        for i, o in enumerate(b):
            e = n[i] * col / N; stat += (o - e) ** 2 / e
    return stat, (len(hists) - 1) * (len(bins) - 1)

def merge(hs):
    out = defaultdict(float)
    for h in hs:
        for g, v in h.items(): out[g] += v
    return out

def pooled(groups):
    s = d = 0.0
    for hs in groups:
        if len(hs) < 2: continue
        a, b = homog(hs); s += a; d += b
    return s, d, (chi2.sf(s, d) if d else float('nan'))

HQ = [3, 4, 5, 7, 8, 9, 11, 12, 15, 24]
TQ = [3, 4, 5, 7, 8, 9, 11, 12]
fails = defaultdict(list)
print("Gap-length distributions of consecutive pairs (chi-square homogeneity, conditional on totals)")
for x in XS:
    print(f"x = {x:.0e}")
    for q in HQ:
        cells = H[x][q]; keys = [k for k in cells if k[0] in units(q) and k[1] in units(q)]
        mo = orbits(q, keys, [lambda k: [mirror(q, k)]])
        s1, d1, p1 = pooled([[cells[k] for k in o] for o in mo])
        line = f"  q={q:2d}  P1 mirror: chi2/dof = {s1:9.1f}/{d1:5.0f} = {s1/d1 if d1 else float('nan'):.3f}  p = {p1:.3g}"
        if d1 and p1 < 1e-4: fails['P1'].append(f"q={q} x={x:.0e}")
        if rad(q) < q:
            fo = orbits(q, keys, [lambda k: [mirror(q, k)], lambda k: translates(q, k)])
            s2, d2, p2 = pooled([[cells[k] for k in o] for o in fo])
            line += f"  | P2 full HL group: {s2:9.1f}/{d2:5.0f} = {s2/d2:.3f}  p = {p2:.3g}"
            if p2 < 1e-4: fails['P2'].append(f"q={q} x={x:.0e}")
        else:
            fo = orbits(q, keys, [lambda k: [mirror(q, k)], lambda k: translates(q, k)])
            byd = defaultdict(list)
            for o in fo: byd[(o[0][1] - o[0][0]) % q].append(merge([cells[k] for k in o]))
            s3, d3, p3 = pooled(list(byd.values()))
            if not d3: print(line + "  | P3 control: n/a (one HL orbit per gap class)"); continue
            line += f"  | P3 control (different HL orbits, same d): {s3:11.1f}/{d3:5.0f} = {s3/d3 if d3 else float('nan'):.1f}  p = {p3:.3g}"
            if x == XS[-1] and q in (5, 7, 11, 15) and not (p3 < 1e-10 and s3 / d3 >= 2): fails['P3'].append(f"q={q}")
        print(line)

def tz(A, B, i, j, sq_i, sq_j):
    """z for mean of stat i in cell A vs stat j in cell B (sums at i/j, sums of squares at sq_i/sq_j)."""
    n1, n2 = A[0], B[0]; m1, m2 = A[i] / n1, B[j] / n2
    v1 = A[sq_i] / n1 - m1 * m1; v2 = B[sq_j] / n2 - m2 * m2
    return (m1 - m2) / math.sqrt(v1 / n1 + v2 / n2)

print("\nConsecutive triples (a,b,c) with gaps g1, g2.  Stats: N=0 S1=1 S2=2 Q1=3 Q2=4 P=5 PP=6")
for x in XS:
    print(f"x = {x:.0e}")
    for q in TQ:
        cells = T[x][q]; done = set(); zs4a = []; zs4b = []
        for k, A in cells.items():
            m = mirror(q, k)
            if m == k or (m, k) in done or m not in cells or min(cells[k][0], cells[m][0]) < 1000: continue
            done.add((k, m)); B = cells[m]
            zs4a += [(A[0] - B[0]) / math.sqrt(A[0] + B[0]), tz(A, B, 1, 2, 3, 4), tz(A, B, 2, 1, 4, 3), tz(A, B, 5, 5, 6, 6)]
        if rad(q) < q:
            done = set()
            for k, A in cells.items():
                for k2 in translates(q, k)[1:]:
                    if (k2, k) in done or k2 not in cells or min(A[0], cells[k2][0]) < 1000: continue
                    done.add((k, k2)); B = cells[k2]
                    zs4b += [tz(A, B, 1, 1, 3, 3), tz(A, B, 2, 2, 4, 4), tz(A, B, 5, 5, 6, 6)]
        if not zs4a: print(f'  q={q:2d}  (cells too small)'); continue
        za = max(map(abs, zs4a)); line = f"  q={q:2d}  P4a mirror (count, g1<->g2 crossed, g1*g2): {len(zs4a):5d} z's, max|z| = {za:.2f}, rms = {math.sqrt(sum(z*z for z in zs4a)/len(zs4a)):.2f}"
        if za > 4.5: fails['P4a'].append(f"q={q} x={x:.0e} max|z|={za:.2f}")
        if zs4b:
            zb = max(map(abs, zs4b)); line += f"  | P4b translation (g1, g2, g1*g2): {len(zs4b):4d} z's, max|z| = {zb:.2f}, rms = {math.sqrt(sum(z*z for z in zs4b)/len(zs4b)):.2f}"
            if zb > 4.5: fails['P4b'].append(f"q={q} x={x:.0e} max|z|={zb:.2f}")
        print(line)

print("\nVerdicts:")
for P in ['P1', 'P2', 'P3', 'P4a', 'P4b']:
    print(f"  {P}: " + ("PASS" if not fails[P] else "FAIL: " + "; ".join(fails[P])))
