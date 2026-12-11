"""Exp 126: compare F_z(1 - theta) (z-measure, n -> oo) with the HL curves.
usage: python3 compare126.py <dir with lam_z{z}_n{n}.txt from zmeas126.c>

F^(n)(s) = P(lambda_1 <= s n), the CDF of lambda_1 interpolated linearly in m = s n; extrapolated in n by a fit
F^(n) = F + a/n + b/n^2 over n = 40, 60, 80, 100 (the spread between the 3-term fit and a 2-term fit on n = 60..100 is
reported as the extrapolation error).  V*(theta): hlstar126.py.  Plain series: 1 - C_z theta^kappa with the analytic C_z.
"""
import os, sys, json
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from hlstar126 import Vstar

NS = [40, 60, 80, 100]
ZS = [0.5, 0.75, 1.25, 2]
THETAS = [0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]


def cdf(d, z, n):
    m, P = [], []
    for line in open(os.path.join(d, f'lam_z{z}_n{n}.txt')):
        a, b = line.split()
        if a == 'total':
            tot = float(b); continue
        m.append(int(a)); P.append(float(b))
    C = np.concatenate([[0.0], np.cumsum(P)])          # C[m] = P(lambda_1 <= m)
    return C, tot


def F_n(C, n, s):
    x = s * n
    i = int(np.floor(x)); fr = x - i
    i = min(max(i, 0), n)
    return C[i] if i == n else C[i] * (1 - fr) + C[i + 1] * fr


if __name__ == '__main__':
    print(provenance_line())
    d = sys.argv[1]
    out = {}
    for z in ZS:
        kap = (z - 1) ** 2
        Cz = float(mp.gamma(z * z) / (mp.gamma(z) ** 2 * mp.gamma(1 + kap)))
        Cs = {n: cdf(d, z, n) for n in NS}
        print(f'\nz = {z}  (kappa = {kap:.4f}; total masses ' + ', '.join(f'{Cs[n][1]:.12f}' for n in NS) + ')')
        print('  theta   F^(40)   F^(60)   F^(80)   F^(100) | F_extrap  +-     | V*(theta)  plain 1-C th^k | V*-F')
        rows = []
        for th in THETAS:
            s = 1 - th
            Fn = np.array([F_n(Cs[n][0], n, s) for n in NS])
            inv = 1 / np.array(NS, float)
            F3 = np.linalg.lstsq(np.vstack([np.ones(4), inv, inv ** 2]).T, Fn, rcond=None)[0][0]
            F2 = np.linalg.lstsq(np.vstack([np.ones(3), inv[1:]]).T, Fn[1:], rcond=None)[0][0]
            Vs = float(Vstar(z, th))
            pl = 1 - Cz * th ** kap
            rows.append(dict(theta=th, Fn=Fn.tolist(), F=F3, Ferr=abs(F3 - F2), Vstar=Vs, plain=pl))
            print(f'  {th:4.2f}  ' + ' '.join(f'{v:8.5f}' for v in Fn) + f' | {F3:8.5f} {abs(F3 - F2):7.5f} | {Vs:9.5f}  {pl:9.5f}    | {Vs - F3:+.5f}')
        out[str(z)] = rows
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'compare126.json'), 'w'), indent=1)
