"""Exp 717: Hecke module of spt(n) mod l on the class e = ((1 - 24n)/l) = -1, and its predicted characteristic polynomials.
usage: spt717.py BINDIR LMFDB6L_DIR LEVEL6_JSONS l,...
Measured: rank r of {spt, T_Q spt : Q prime 5..43, Q != l} (T_Q as in exp 714) and char polys of T_5, T_7 on a greedy basis.
Predicted: product of (i) chi12(Q) a_Q on the level-6l weight-2 newspace with w2 = w3 = wl = -1 (exp 716),
(ii) the Eisenstein factor x - chi12(Q)(1 + Q), (iii) chi12(Q) a_Q(f) / Q for the level-6 newforms f of weight l + 3 with
w_p = -(p/l) for p = 2, 3."""
import os, sys, json, numpy as np
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab import spthecke as M
from primelab import newspace6l as NS
WORDS = [()] + [(q,) for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)]
def leg(a, p):
    a %= p; return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
def chi12(q): return 1 if q % 12 in (1, 11) else -1
def polymul(a, b, l): return NS.polymul(a, b, l)
def cp_weight(f, q, l, k):
    """char poly (leading first) of a_q over the orbit of f, weight k, from traces; None if q^d > len(traces)."""
    d = int(f['dim']); t = f['traces']
    if q ** d > len(t): return None
    s = [d]; comb = {0: 1}
    for kk in range(1, d + 1):
        new = {}
        for j, c in comb.items():
            new[j + 1] = new.get(j + 1, 0) + c
            if j >= 1: new[j - 1] = new.get(j - 1, 0) + q ** (k - 1) * c
        comb = new; s.append(sum(c * (d if j == 0 else t[q ** j - 1]) for j, c in comb.items()))
    e = [Fraction(1)]
    for kk in range(1, d + 1): e.append(sum((-1) ** (i - 1) * e[kk - i] * s[i] for i in range(1, kk + 1)) / kk)
    return [int((-1) ** kk * e[kk]) % l for kk in range(d + 1)]
def scale_roots(P, c, l):
    """polynomial whose roots are c * (roots of P), P monic leading first."""
    d = len(P) - 1; return [(P[i] * pow(c, i, l)) % l for i in range(d + 1)]
def predicted(l, ldir, lev6):
    F = NS.load(ldir, l); d = sum(int(f['dim']) for f in F)
    w = {2: -leg(2, l), 3: -leg(3, l)}
    G = [f for f in lev6 if int(f['weight']) == l + 3 and all(e == w[p] for p, e in f['atkin_lehner_eigenvals'])]
    g = sum(int(f['dim']) for f in G); out = {}
    for q in (5, 7):
        if q == l: continue
        P = NS.charpoly(F, q, l)
        if P is None: out[q] = None; continue
        P = polymul(P, [1, (-chi12(q) * (1 + q)) % l], l)
        for f in G:
            c = cp_weight(f, q, l, l + 3)
            if c is None: P = None; break
            P = polymul(P, scale_roots(c, chi12(q) * pow(q, -1, l) % l, l), l)
        out[q] = P
    return d, g, out
if __name__ == '__main__':
    bdir, ldir = sys.argv[1], sys.argv[2]; lev6 = []
    for fn in sys.argv[3].split(','):
        lev6 += json.load(open(fn))['data']
    lev6 = list({f['label']: f for f in lev6}.values())
    print(provenance_line()); print("# spt717: e = -1 part of spt mod l; words", WORDS)
    for l in [int(x) for x in sys.argv[4].split(',')]:
        d, g, pred = predicted(l, ldir, lev6)
        maxw = max(int(f['weight']) for f in lev6)
        print(f"l={l} predicted rank {d + 1 + g} = newspace {d} + Eisenstein 1 + weight-{l + 3} level-6 {g}" + ('' if l + 3 < maxw else ' (LEVEL-6 DATA MISSING)'))
        s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64)
        n = np.arange(len(s)); a = np.where(M.legv(1 - 24 * n, l) == -1, s, 0); a[0] = 0
        words = [w for w in WORDS if l not in w]
        vecs = [M.apply(a, w, l) for w in words]; m = min(len(v) for v in vecs)
        idx, _ = M.rref_rows(np.array([v[:m] for v in vecs]), l); B = [words[i] for i in idx]; r = len(B)
        print(f"l={l} rank {r} of {len(words)} vectors on n<={m - 1} basis {B}", flush=True)
        for q in (5, 7):
            if q == l: continue
            TB = [M.apply(a, w + (q,), l) for w in B]; BB = [M.apply(a, w, l) for w in B]; mm = min(len(v) for v in TB)
            X = np.array([v[:mm] for v in BB]); Y = np.array([v[:mm] for v in TB]); ri, _ = M.rref_rows(X.T.copy(), l)
            if len(ri) < r: print(f"l={l} Q={q} too few rows ({mm})"); continue
            Mq = M.solve_mod(X.T[ri], Y.T[ri], l); fail = int((((X.T @ Mq) - Y.T) % l != 0).any(axis=1).sum())
            print(f"l={l} Q={q} rows {mm} failures {fail} charpoly {M.charpoly(Mq, l)} predicted {pred[q]}", flush=True)
