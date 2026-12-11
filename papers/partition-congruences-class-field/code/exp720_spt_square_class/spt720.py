"""Exp 720: Hecke module of spt(n) mod l on the square class e = ((1 - 24n)/l) = +1, and its predicted characteristic polynomials.
usage: spt720.py BINDIR LEVEL6_JSONS l,...
Measured: rank r of {w, T_Q w : Q prime 5..43, Q != l}, w = spt mod l restricted to e = +1 (T_Q as in exp 714, lib spthecke),
and the characteristic polynomials of T_5, T_7 on a greedy basis, with the number of rows where T_Q B = B M_Q fails.
Predicted (pred720.txt): the Eisenstein factor x - chi12(Q)(1 + Q) times chi12(Q) a_Q(f) / Q over the level-6 newforms f of
weight l + 3 with w_p = -(p/l), p = 2, 3 (exp 717's piece G_l), and nothing from exp 716's weight-2 newspace; rank 1 + g_l."""
import os, sys, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab import spthecke as M
from primelab import newspace6l as NS
from primelab import level6k as LK
WORDS = [()] + [(q,) for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)]
def leg(a, p):
    a %= p; return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)
def predicted(l, lev6):
    w = {2: -leg(2, l), 3: -leg(3, l)}
    G = [f for f in lev6 if int(f['weight']) == l + 3 and all(e == w[p] for p, e in f['atkin_lehner_eigenvals'])]
    g = sum(int(f['dim']) for f in G); out = {}
    for q in (5, 7):
        if q == l: continue
        P = [1, (-M.chi12(q) * (1 + q)) % l]
        for f in G:
            c = LK.cp_weight(f, q, l, l + 3)
            if c is None: P = None; break
            P = NS.polymul(P, LK.scale_roots(c, M.chi12(q) * pow(q, -1, l) % l, l), l)
        out[q] = P
    return g, out
if __name__ == '__main__':
    bdir = sys.argv[1]; lev6 = []
    for fn in sys.argv[2].split(','):
        lev6 += json.load(open(fn))['data']
    lev6 = list({f['label']: f for f in lev6}.values()); maxw = max(int(f['weight']) for f in lev6)
    print(provenance_line()); print("# spt720: e = +1 part of spt mod l; words", WORDS)
    for l in [int(x) for x in sys.argv[3].split(',')]:
        s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64)
        n = np.arange(len(s)); w = np.where(M.legv(1 - 24 * n, l) == 1, s, 0); w[0] = 0
        words = [x for x in WORDS if l not in x]
        vecs = [M.apply(w, x, l) for x in words]; m = min(len(v) for v in vecs)
        idx, _ = M.rref_rows(np.array([v[1:m] for v in vecs]), l); B = [words[i] for i in idx]; r = len(B)
        if l + 3 <= maxw:
            g, pred = predicted(l, lev6); gs = str(g)
        else:
            g, pred, gs = None, {}, 'n/a'
        print(f"l={l} rank {r} of {len(words)} on n<={m - 1} g {gs} predicted_rank {1 + g if g is not None else 'n/a'} basis {B}", flush=True)
        for q in (5, 7):
            if q == l: continue
            TB = [M.apply(w, x + (q,), l) for x in B]; BB = [M.apply(w, x, l) for x in B]; mm = min(len(v) for v in TB)
            X = np.array([v[1:mm] for v in BB]); Y = np.array([v[1:mm] for v in TB])
            ri, _ = M.rref_rows(X.T.copy(), l)
            if len(ri) < r: print(f"l={l} Q={q} too few rows ({mm})"); continue
            Mq = M.solve_mod(X.T[ri], Y.T[ri], l)
            fail = int((((X.T @ Mq) - Y.T) % l != 0).any(axis=1).sum())
            print(f"l={l} Q={q} rows {mm - 1} failures {fail} measured {M.charpoly(Mq, l)} predicted {pred.get(q, 'n/a')}", flush=True)
