"""exp255 analysis: mirror tests on the tables written by mirror255.c.
usage: python3 ana255.py table.txt [xmin]"""
import sys, math
from collections import defaultdict
from math import gcd

def load(fn):
    T = defaultdict(dict)            # T[(x,q)][(a,b)] = (N, S1, S2)
    for line in open(fn):
        if line.startswith('#') or not line.strip(): continue
        x, q, a, b, n, s1, s2 = line.split()
        T[(float(x), int(q))][(int(a), int(b))] = (float(n), float(s1), float(s2))
    return T

def msd(n, s1, s2):
    m = s1/n; v = s2/n - m*m
    return m, v/n                     # mean, variance of the mean

def analyse(tab, q):
    cls = [a for a in range(q) if gcd(a, q) == 1]
    neg = lambda a: (-a) % q
    out = {}
    agg = lambda keys: tuple(sum(tab.get(k, (0, 0, 0))[i] for k in keys) for i in range(3))
    # mean gaps: forward after a, backward before a
    F = {a: agg([(a, b) for b in cls]) for a in cls}
    B = {a: agg([(c, a) for c in cls]) for a in cls}
    P1 = []
    for a in cls:
        if a == neg(a): continue
        mf, vf = msd(*F[a]); mb, vb = msd(*B[neg(a)]); mf2, vf2 = msd(*F[neg(a)]); mbs, vbs = msd(*B[a])
        # SE conditional on the cell counts: each gap independent within its (a,b) cell
        nF = F[a][0]; nB = B[neg(a)][0]; var = 0.0
        for (c, d), (n, s1, s2) in tab.items():
            w = (1/nF if c == a else 0) - (1/nB if d == neg(a) else 0)
            if w: var += w*w*(s2 - s1*s1/n)
        P1.append(dict(a=a, F=mf, Bm=mb, d=mf-mb, z=(mf-mb)/math.sqrt(var), zind=(mf-mb)/math.sqrt(vf+vb),
                       classdiff=mf-mf2, naive=mf-mbs, znaive=(mf-mbs)/math.sqrt(vf+vbs)))
    # pair level
    P2 = []
    seen = set()
    for (a, b) in tab:
        m = (neg(b), neg(a))
        if m == (a, b) or (m, (a, b)) in seen: continue
        seen.add(((a, b), m))
        n1, s1, t1 = tab[(a, b)]; n2, s2, t2 = tab.get(m, (0, 0, 0))
        if n1 < 50 or n2 < 50: continue
        l1, v1 = msd(n1, s1, t1); l2, v2 = msd(n2, s2, t2)
        zc = (n1-n2)/math.sqrt(n1+n2)
        P2.append(dict(ab=(a, b), mir=m, N1=n1, N2=n2, rel=(n1-n2)/(0.5*(n1+n2)), zc=zc,
                       dl=l1-l2, zl=(l1-l2)/math.sqrt(v1+v2)))
    # swap control (a,b) vs (b,a)
    SW = []
    for (a, b) in tab:
        if a < b and (b, a) in tab:
            n1 = tab[(a, b)][0]; n2 = tab[(b, a)][0]
            SW.append(dict(ab=(a, b), rel=(n1-n2)/(0.5*(n1+n2))))
    # violation identity: sum_b [N(a,b)-N(-b,-a)] vs pi(a)-pi(-a)
    ID = []
    for a in cls:
        lhs = sum(tab.get((a, b), (0,))[0] - tab.get((neg(b), neg(a)), (0,))[0] for b in cls)
        rhs = F[a][0] - F[neg(a)][0]       # forward-counted class sizes
        ID.append((a, lhs, rhs))
    return P1, P2, SW, ID

if __name__ == '__main__':
    T = load(sys.argv[1]); xmin = float(sys.argv[2]) if len(sys.argv) > 2 else 0
    for (x, q) in sorted(T):
        if x < xmin: continue
        P1, P2, SW, ID = analyse(T[(x, q)], q)
        z1 = max((abs(r['z']) for r in P1), default=0)
        d1 = max((abs(r['d']) for r in P1), default=0)
        cd = max((abs(r['classdiff']) for r in P1), default=0)
        zn = min((abs(r['znaive']) for r in P1 if abs(r['classdiff']) > 0.1), default=float('nan'))
        zl = max((abs(r['zl']) for r in P2), default=0)
        zc = max((abs(r['zc']) for r in P2), default=0)
        rc = max((abs(r['rel']) for r in P2 if r['N1'] > 1e6), default=float('nan'))
        sw = max((abs(r['rel']) for r in SW), default=0)
        chi_l = sum(r['zl']**2 for r in P2); chi_c = sum(r['zc']**2 for r in P2)
        print(f"x={x:.0e} q={q:2d} | P1 max|d|={d1:.4f} max|z|={z1:.2f} classdiff={cd:.3f} naive min|z|={zn:.0f} "
              f"| P2 n={len(P2)} len max|z|={zl:.2f} chi2={chi_l:.1f} cnt max|z|={zc:.2f} chi2={chi_c:.1f} max rel={rc:.1e} | swap max rel={sw:.3f}")

def decompose(tab, q):
    """F(a)-B(-a) = count part (mirror-pooled pair lengths, real counts) + length part."""
    cls = [a for a in range(q) if gcd(a, q) == 1]; neg = lambda a: (-a) % q
    def lbar(a, b):
        m = (neg(b), neg(a)); n1, s1, _ = tab.get((a, b), (0, 0, 0)); n2, s2, _ = tab.get(m, (0, 0, 0))
        if m == (a, b): return s1/n1 if n1 else 0
        return (s1+s2)/(n1+n2) if n1+n2 else 0
    res = []
    for a in cls:
        if a == neg(a): continue
        nF = sum(tab.get((a, b), (0,))[0] for b in cls); nB = sum(tab.get((c, neg(a)), (0,))[0] for c in cls)
        cF = sum(tab.get((a, b), (0,))[0]*lbar(a, b) for b in cls)/nF
        cB = sum(tab.get((c, neg(a)), (0,))[0]*lbar(c, neg(a)) for c in cls)/nB
        sF = sum(tab.get((a, b), (0, 0))[1] for b in cls)/nF; sB = sum(tab.get((c, neg(a)), (0, 0))[1] for c in cls)/nB
        res.append((a, sF-sB, cF-cB, (sF-sB)-(cF-cB)))
    return res
