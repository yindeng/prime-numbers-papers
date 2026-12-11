"""Exp 130 analysis: V(theta, x) at five heights, the fit V = V_inf + a/L, and grades P1-P3 of pred130.txt.
usage: python3 ana130.py <dir with plan.txt and h<e>.* from win130.c>"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar

DIALS = [0.5, 1j, 0.5 + 0.5j]
THETAS = [0.2, 0.3, 0.4]
PLAIN = {0.5: [0.1485, 0.0577, -0.0126], 1j: [0.9265, 0.8346, 0.7059], 0.5 + 0.5j: [0.2856, 0.1251, -0.0103]}


def detrended_V(sums, Y, D, nblock=20):
    M = len(sums); t = np.linspace(-1, 1, M)
    X = np.vstack([np.ones(M), t, t * t]).T
    res = sums - X @ np.linalg.lstsq(X, sums, rcond=None)[0]
    a2 = np.abs(res) ** 2
    V = a2.sum() / (M - 3) / (Y * D)
    nb = min(nblock, max(5, M // 30))
    vb = np.array([b.mean() for b in np.array_split(a2, nb)]) / (Y * D)
    return V, vb.std(ddof=1) / np.sqrt(nb), M


def main(d):
    print(provenance_line())
    plan = [l.split() for l in open(os.path.join(d, 'plan.txt'))]
    rows = {}
    for e, x, N, Ys in plan:
        x0, N = float(x), int(N); L = np.log(x0 + N / 2)
        tot = open(os.path.join(d, f'h{e}.tot.txt')).read().split('\n')
        Ys = [int(v) for v in Ys.split(',')]
        for k, dial in enumerate(DIALS):
            S2 = float(tot[1 + k].split()[2]); D = S2 / N
            for th, Y in zip(THETAS, Ys):
                W = np.fromfile(os.path.join(d, f'h{e}.Y{Y}.bin'), np.complex128).reshape(-1, 3)[:, k]
                if isinstance(dial, float):
                    W = W.real
                V, err, M = detrended_V(W, Y, D)
                rows.setdefault((dial, th), []).append((int(e), L, np.log(Y) / np.log(x0), V, err, M))
    ok1 = ok2 = ok3 = True
    for (dial, th), rr in rows.items():
        Vs = float(Vstar(dial, complex(dial).conjugate(), th).real)
        L = np.array([r[1] for r in rr]); V = np.array([r[3] for r in rr]); sg = np.array([r[4] for r in rr])
        A = np.vstack([np.ones_like(L), 1 / L]).T / sg[:, None]
        coef, *_ = np.linalg.lstsq(A, V / sg, rcond=None)
        cov = np.linalg.inv(A.T @ A)
        Vinf, sVinf = coef[0], np.sqrt(cov[0, 0])
        chi2 = np.sum(((V - np.vstack([np.ones_like(L), 1 / L]).T @ coef) / sg) ** 2)
        p1 = abs(Vinf - Vs) <= max(3 * sVinf, 0.03)
        p2 = abs(V[-1] - Vs) < abs(V[0] - Vs)
        pl = PLAIN[dial][THETAS.index(th)]
        print(f'\nz={dial}, theta={th}:  V* = {Vs:.5f}, plain = {pl:.4f}')
        for r in rr:
            print(f'   1e{r[0]:<3d} theta_eff={r[2]:.4f}  M={r[5]:<8d} V = {r[3]:.5f} +- {r[4]:.5f}')
        print(f'   fit V_inf = {Vinf:.5f} +- {sVinf:.5f}  (a = {coef[1]:+.3f}, chi2 = {chi2:.1f} on {len(L) - 2})'
              f'   P1 {"pass" if p1 else "FAIL"}   P2 {"pass" if p2 else "FAIL"}', end='')
        ok1 &= p1; ok2 &= p2
        if dial in (0.5, 0.5 + 0.5j) and th in (0.3, 0.4):
            p3 = abs(Vinf - Vs) < abs(Vinf - pl); ok3 &= p3
            print(f'   P3 {"pass" if p3 else "FAIL"}', end='')
        print()
    print(f'\nP1: {ok1}   P2: {ok2}   P3: {ok3}')


if __name__ == '__main__':
    main(sys.argv[1])
