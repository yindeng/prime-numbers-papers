"""Exp 202: the z-measure's r-coordinate terms against the one-swap curve above theta = 1/2.
usage: python3 ana202.py "40 60 80 100" [tag]   -> ana202{tag}_out.txt, ana202{tag}.json

From lam202/lam_z{z}_n{n}.txt (primelab/zmeas ... fm): F^(n)(s) = P(lambda_1 <= s n) and E_r^(n)(s) = E[binom(N_{s n}, r)],
N_m = number of rows > m, interpolated linearly in m = s n, extrapolated in n by F + a/n + b/n^2 (as exp 126; the spread
against the 2-term fit on the largest three n is the quoted error).  s = 1 - theta.
  (A) one-point continuation: 1 - E_1(theta) against V*(theta) = primelab.zmeasure.Vstar  (exp 126/129's series, which
      equals F_z(1 - theta) only for theta <= 1/2);
  (B) two-coordinate term: T_2(theta) = E_2(theta); F = V* + T_2 - E_3 + ...  (Gorodetsky-Rodgers A.5), so above 1/2 the
      gap F - V* should be E_2 (minus E_3 beyond 2/3);
  (C) exact integer-k references from sym202.Pi_k: E_r = binom(k, r) Pi_k(r; s);
  (D) the order of vanishing of T_2 at theta = 1/2+: log-log slope of E_2 against (2 theta - 1), against (z - 2)^2 + 3
      (the continuation in k of Bettin-Conrey's zero order (k - r)^2 + r^2 - 1 at r = 2).
"""
import os, sys, json
import numpy as np
import mpmath as mp
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar
from sym202 import Pi_k, s as S_SYM

HERE = os.path.dirname(os.path.abspath(__file__))
ZS = [0.5, 0.75, 1.25, 1.5, 2, 3]
THETAS = [0.3, 0.4, 0.5, 0.55, 0.6, 0.65, 0.7, 0.8, 0.9]
out = []
def log(t=''):
    print(t); out.append(t)


def load(z, n):
    P, E = [], []
    for line in open(os.path.join(HERE, 'lam202', f'lam_z{z}_n{n}.txt')):
        a = line.split()
        if a[0] == 'fm': E.append([float(v) for v in a[2:]])
        elif a[0] != 'total': P.append(float(a[1]))
    C = np.concatenate([[0.0], np.cumsum(P)])           # C[m] = P(lambda_1 <= m)
    return C, np.array(E)                               # E[m] = (E1, E2, E3) at m = 0..n


def interp(arr, n, s):
    x = s * n; i = min(max(int(np.floor(x)), 0), n); fr = x - i
    return arr[i] if i >= n else arr[i] * (1 - fr) + arr[i + 1] * fr


def extrap(ns, vals):
    inv = 1 / np.array(ns, float); vals = np.array(vals)
    if len(ns) >= 3:
        f3 = np.linalg.lstsq(np.vstack([np.ones(len(ns)), inv, inv ** 2]).T, vals, rcond=None)[0][0]
        f2 = np.linalg.lstsq(np.vstack([np.ones(len(ns) - 1), inv[1:]]).T, vals[1:], rcond=None)[0][0]
        return f3, abs(f3 - f2)
    f2 = np.linalg.lstsq(np.vstack([np.ones(len(ns)), inv]).T, vals, rcond=None)[0][0]
    return f2, abs(f2 - vals[-1])


if __name__ == '__main__':
    log(provenance_line())
    NS = [int(v) for v in sys.argv[1].split()]
    tag = sys.argv[2] if len(sys.argv) > 2 else ''
    res = {}
    for z in ZS:
        data = {n: load(z, n) for n in NS}
        exact = None
        if float(z).is_integer():
            k = int(z)
            exact = {r: sp.lambdify(S_SYM, sp.binomial(k, r) * Pi_k(r, k), 'mpmath') for r in (1, 2, 3) if r <= k}
        log(f'\n== z = {z}   (n = {NS})')
        log('  theta |   F_ex    +-    |  1-E1_ex  +-    | V*(theta) | 1-E1 - V* |   E2_ex   +-    | F - V*   | E3_ex   ' + ('| exact E1    E2' if exact else ''))
        rows = []
        for th in THETAS:
            s = 1 - th
            Fn = [interp(data[n][0], n, s) for n in NS]
            E1n = [interp(data[n][1][:, 0], n, s) for n in NS]
            E2n = [interp(data[n][1][:, 1], n, s) for n in NS]
            E3n = [interp(data[n][1][:, 2], n, s) for n in NS]
            F, Fe = extrap(NS, Fn); E1, E1e = extrap(NS, E1n); E2, E2e = extrap(NS, E2n); E3, E3e = extrap(NS, E3n)
            V = float(mp.re(Vstar(z, z, th)))
            row = dict(theta=th, F=F, Fe=Fe, E1=E1, E1e=E1e, E2=E2, E2e=E2e, E3=E3, E3e=E3e, Vstar=V)
            ex = ''
            if exact:
                e1 = float(exact[1](mp.mpf(s))) if s < 1 else 0.0
                e2 = float(exact[2](mp.mpf(s))) if s < 0.5 else 0.0
                row.update(E1_exact=e1, E2_exact=e2)
                ex = f'| {e1:9.5f} {e2:9.5f}'
            rows.append(row)
            log(f'  {th:4.2f}  | {F:8.5f} {Fe:6.5f} | {1 - E1:8.5f} {E1e:6.5f} | {V:9.5f} | {1 - E1 - V:+9.5f} | {E2:8.5f} {E2e:6.5f} | {F - V:+8.5f} | {E3:7.5f} {ex}')
        # (D) slope of E2 in (2 theta - 1) from the three points theta = 0.55, 0.6, 0.65 (E2 small; use extrapolated values)
        pts = [(2 * r['theta'] - 1, r['E2']) for r in rows if 0.55 <= r['theta'] <= 0.7 and r['E2'] > 0]
        if len(pts) >= 2:
            x = np.log([p[0] for p in pts]); y = np.log([p[1] for p in pts])
            slope = np.polyfit(x, y, 1)[0]
            log(f'  (D) log-log slope of E2 vs (2 theta - 1) on theta in [0.55, 0.7]: {slope:.3f}   continuation (z-2)^2+3 = {(z - 2) ** 2 + 3:.4f}')
            res[str(z)] = dict(rows=rows, slope=float(slope))
        else:
            res[str(z)] = dict(rows=rows, slope=None)
    json.dump(res, open(os.path.join(HERE, f'ana202{tag}.json'), 'w'), indent=1)
    open(os.path.join(HERE, f'ana202{tag}_out.txt'), 'w').write('\n'.join(out) + '\n')
