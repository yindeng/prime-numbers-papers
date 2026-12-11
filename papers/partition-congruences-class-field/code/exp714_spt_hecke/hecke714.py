"""Exp 714: test the weight-3/2 Hecke relation for a(n) = 12 spt(n) + (24n-1) p(n) mod l.
usage: hecke714.py BINDIR l,... n0:n1   (n' in (n0, n1]; prints, for each l, e, Q: best lambda (mode), fits, total,
and the failures of the frozen lambda when one is given in FROZEN below)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
FROZEN = {17: {5: 2, 7: 0, 11: 13, 13: 15, 19: 13, 23: 0}, 19: {5: 0, 7: 4, 11: 0, 13: 15, 17: 13, 23: 13},
          29: {5: 1, 7: 28, 11: 27, 13: 0, 17: 3, 19: 1, 23: 25}, 31: {5: 30, 7: 2, 11: 28, 13: 30, 17: 28, 19: 5, 23: 4},
          37: {5: 0, 7: 1, 11: 3, 13: 36, 17: 3, 19: 7, 23: 3}, 23: {17: 4}}
QS = (5, 7, 11, 13, 17, 19, 23)
def legv(a, q):
    a = a % q; t = np.zeros(q, int); t[[(k * k) % q for k in range(1, q)]] = 1
    r = np.where(t[a] == 1, 1, -1); r[a == 0] = 0; return r
def chi12(q): return 1 if q % 12 in (1, 11) else -1
if __name__ == '__main__':
    bdir = sys.argv[1]; L = [int(x) for x in sys.argv[2].split(',')]; n0, n1 = (int(float(x)) for x in sys.argv[3].split(':'))
    print(provenance_line()); print(f"# hecke714: n' in ({n0}, {n1}]; relation a(Q^2N) + chi12(Q)(-N/Q)a(N) + Q a(N/Q^2) = lam a(N) mod l")
    for l in L:
        s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64); p = np.fromfile(f'{bdir}/p{l}.bin', np.uint8).astype(np.int64)
        n = np.arange(len(s)); a = (12 * s + ((24 * n - 1) % l) * p) % l; top = min(n1, len(s) - 1)
        inv = np.array([0] + [pow(k, -1, l) for k in range(1, l)])
        for q in QS:
            if q == l: continue
            m2 = np.arange(n0 + 1, top + 1); M2 = 24 * m2 - 1; k = M2 % (q * q) == 0; m2 = m2[k]; N = M2[k] // (q * q)
            m = (N + 1) // 24; e = legv(1 - 24 * m2, l); chi = legv(-N, q)
            third = np.zeros(len(m), np.int64); h = N % (q * q) == 0; third[h] = a[((N[h] // (q * q)) + 1) // 24]
            lhs = (a[m2] + chi12(q) * chi * a[m] + q * third) % l
            for E in (-1, 1):
                sel = e == E; nz = sel & (a[m] != 0)
                imp = (lhs[nz] * inv[a[m[nz]]]) % l; vals, cnt = np.unique(imp, return_counts=True); best = int(vals[cnt.argmax()])
                fit = int(((lhs[sel] - best * a[m[sel]]) % l == 0).sum()); tot = int(sel.sum())
                fz = FROZEN.get(l, {}).get(q) if E == -1 else None
                ff = '' if fz is None else f" frozen {fz} failures {int(((lhs[sel] - fz * a[m[sel]]) % l != 0).sum())}"
                print(f"l={l} e={E:+d} Q={q} best {best} fits {fit}/{tot} ({fit / max(tot, 1):.4f}){ff}", flush=True)
