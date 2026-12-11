"""Referee R4: brute-force evaluation of a 'near' box sum (toy scale).  delta = 1, d1 = 1, u = 1,
v, e3, e2 in [Z, 2Z), H ~ Z^3 (so Q ~ H and q = v*e3 ~ N^2: the range where Weil's bound fails and
(W4) is needed).  For every outer pair (v,e3) compute Xi = sum_{e2} b(e2) E(c;Q) exactly and compare with
(a) the trivial bound sum |b(e2)| |E| of Lemma Xi(i);  (b) the classes 'both moduli prime' (the toy analogue of
the exceptional triples), 'one prime', 'none prime'.  This cannot test the paper's bounds at its parameters
(lambda = (ln H)^40); it tests that nothing systematic (a hidden main term) sits in Xi for prime moduli."""
import math, sys
from math import gcd
import numpy as np
Z = 256 if len(sys.argv) < 2 else int(sys.argv[1])
H = 2.5*Z**3
def fac(n):
    f = []; d = 3
    while d*d <= n:
        while n % d == 0: f.append(d); n //= d
        d += 2
    if n > 1: f.append(n)
    return f
bv = {}; isp = {}
for n in range(Z | 1, 2*Z, 2):
    f = fac(n)
    if len(set(f)) == len(f):
        b = 1.0
        for p in f: b /= (p-4)
        bv[n] = b; isp[n] = (len(f) == 1)
ns = sorted(bv)
def Efun(frac, Q):
    # frac = c/Q mod 1 ; E(c;Q) = sum_k w(c + kQ) - H/Q
    c = frac*Q; tot = 0.0
    K = int(H/Q) + 2
    for k in range(-K-1, K+1):
        h = abs(c + k*Q)
        if h < H: tot += 1 - h/H
    return tot - H/Q
res = {"both prime": [], "one prime": [], "none prime": []}
TB = 0.0; triv = 0.0; mass = 0.0
for v in ns:
    for e3 in ns:
        if gcd(v, e3) > 1: continue
        xi = 0.0; tb = 0.0; sb = 0.0
        for e2 in ns:
            if gcd(e2, v*e3) > 1: continue
            Q = v*e2*e3
            # c = 0 (v), 1 (e2), -1 (e3):  c/Q = inv(v e3 mod e2)/e2 - inv(v e2 mod e3)/e3  (mod 1)
            fr = (pow(v*e3, -1, e2)*e3 - pow(v*e2, -1, e3)*e2) % (e2*e3) / (e2*e3)
            E = Efun(fr, Q)
            xi += bv[e2]*E; tb += abs(bv[e2]*E); sb += abs(bv[e2])
        w = abs(bv[v]*bv[e3])
        TB += bv[v]*bv[e3]*xi; triv += w*tb; mass += w*sb
        key = "both prime" if isp[v] and isp[e3] else ("one prime" if isp[v] or isp[e3] else "none prime")
        res[key].append((w, xi, tb))
print("toy near box: u=1, v,e3,e2 in [%d,%d), H = %.3g" % (Z, 2*Z, H))
print("  T_B = %+.6f ;  sum|beta||E| = %.6f ;  sum|beta| = %.6f ;  |T_B|/sum|beta||E| = %.4f" % (TB, triv, mass, abs(TB)/triv))
for key, L in res.items():
    w = np.array([x[0] for x in L]); xi = np.array([x[1] for x in L]); tb = np.array([x[2] for x in L])
    print("  %-10s: %6d outer pairs, weight %.5f,  sum w*Xi = %+.6f,  sum w*|Xi| = %.6f,  sum w*trivial = %.6f,  ratio sum w|Xi| / sum w*trivial = %.4f, signed/trivial = %+.4f"
          % (key, len(L), w.sum(), (w*xi*np.sign(1)).sum(), (w*np.abs(xi)).sum(), (w*tb).sum(), (w*np.abs(xi)).sum()/(w*tb).sum(), (np.array([x[0] for x in L])*xi).sum()/(w*tb).sum()))
