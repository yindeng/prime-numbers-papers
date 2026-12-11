"""Exp 234: registered predictions for c_k = -Cov(N_1, N_k) log x / Y on exp 229's set A cells (k = 2, 3, 4).
Finite x: Cov/Y = -m_1 m_k - S_1k  (one-swap, cross234 = zkext with cross sums; S = S(10Y) + [S(10Y) - S(5Y)], beta = 1,
L = log(x0 + N/2), model densities m_k).  Large x: c_k -> -v_{0,k-1}(theta), v_{0,d} = [w^d] (sin pi w/pi w) int_theta^1 ((1-u)/u)^w du.
usage: python3 pred234.py > pred234_values.txt"""
import os, sys, math, subprocess
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zkext import DIALS24
HERE = os.path.dirname(os.path.abspath(__file__))
mp.mp.dps = 25
CELLS = [(9, 1e9, 2e8), (11, 1e11, 1e9), (13, 1e13, 1e9), (15, 1e15, 1e9)]


def cross(L, Y):
    with open(DIALS24) as f:
        out = subprocess.run([os.path.join(HERE, 'cross234'), f'{L:.17g}', str(Y), str(10 * Y), '1'], stdin=f,
                             capture_output=True, text=True, check=True).stdout.strip().split('\n')
    m = [float(v) for v in out[0].split()[1:]]
    rows = {int(l.split()[0]): [float(v) for v in l.split()[1:]] for l in out[1:]}
    S = [2 * b - a for a, b in zip(rows[5 * Y], rows[10 * Y])]
    return m, S


def vlim(th, D=4):
    G = lambda w: mp.sinc(mp.pi * w) * mp.quad(lambda u: ((1 - u) / u) ** w, [th, 1])
    return [float(mp.diff(G, 0, d) / mp.factorial(d)) for d in range(D)]


print(provenance_line())
print('cell        theta      Y   k   c_pred(finite)   c_lim = -v_0,k-1')
for th in (0.2, 0.3, 0.4):
    v = vlim(th)
    for e, x0, N in CELLS:
        L = math.log(x0 + N / 2); Y = round(x0 ** th)
        m, S = cross(L, Y)
        for k in (2, 3, 4):
            c = L * (m[0] * m[k - 1] + S[k - 1])
            print(f'h{e:<3d}  {th:.1f}  {Y:8d}   {k}   {c:+.5f}         {-v[k - 1]:+.5f}', flush=True)
