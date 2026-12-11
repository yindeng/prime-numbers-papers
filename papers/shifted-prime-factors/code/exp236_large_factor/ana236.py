"""Exp 236: density of p with P+(p+2) > p^c from the '+lpf' histograms; model (HL), base (random odd), data;
Pomerance's 1 - rho(1/c); proven bounds; split of mean Omega(p+2) into the provable part and the open part.
usage: python3 ana236.py [data]  (reads model236_h*.txt / data236_h*.txt, and ../exp235_fixed_size_shape/ for means)"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto

HS = [12, 14, 16, 18]
NB = 1000
CS = [0.30, 0.40, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 0.99]


def dickman(u, n=200000):
    """rho(u) by the integral equation on a grid (u <= 10)."""
    if u <= 1: return 1.0
    h = 10.0 / n; g = np.arange(n + 1) * h; r = np.ones(n + 1)
    k = int(round(1 / h))
    for i in range(k + 1, n + 1):  # u rho'(u) = -rho(u-1): trapezoid step
        r[i] = r[i - 1] - h * 0.5 * (r[i - 1 - k] / g[i - 1] + r[i - k] / g[i])
    return float(np.interp(u, g, r))


def hist(fn, col):
    H = np.zeros(NB + 1)
    for line in open(fn):
        if line.startswith('L '):
            a = line.split(); H[int(a[2])] += float(a[3 + col])
    return H


def dens(H, c):
    return H[int(round(c * NB)):].sum() / H.sum()


def provable_part(x):
    """sum over odd l <= sqrt(x) of E v_l(p+2) = l/(l-1)^2 (all powers)."""
    P = primes_upto(int(math.isqrt(x)) + 1)[1:].astype(float)
    return float((P / (P - 1) ** 2).sum())


if __name__ == '__main__':
    data = len(sys.argv) > 1 and sys.argv[1] == 'data'
    print(provenance_line())
    pom = {c: 1 - dickman(1 / c) for c in CS}
    print('# Pomerance 1 - rho(1/c):', ' '.join(f'{c}:{pom[c]:.5f}' for c in CS))
    for h in HS:
        x0 = 10 ** h
        M = hist(f'model236_h{h}.txt', 0); B = hist(f'model236_h{h}.txt', 1)
        D = hist(f'data236_h{h}.txt', 2) if data else None
        print(f'\n## p in (1e{h}, 1e{h}+2e9]  (log x = {h*math.log(10):.2f}; twins share: model {M[NB]/M.sum():.6f}' +
              (f', data {D[NB]/D.sum():.6f}' if data else '') + ')')
        print('   c     Pomerance  model     model-Pom  base(odd)  model-base' + ('   data      data-model  z' if data else ''))
        for c in CS:
            m, b = dens(M, c), dens(B, c)
            s = f'  {c:.2f}  {pom[c]:.5f}  {m:.5f}  {m-pom[c]:+.5f}  {b:.5f}   {m-b:+.5f}'
            if data:
                N = D.sum(); d = dens(D, c); sd = math.sqrt(m * (1 - m) / N)
                s += f'   {d:.5f}  {d-m:+.6f}  {(d-m)/sd:+.2f}'
            print(s)
        A = provable_part(x0)
        print(f'   provable part of mean Omega(p+2): A = sum_(l<=sqrt x) l/(l-1)^2 = {A:.5f}; model open part delta(1/2) = {dens(M, 0.5):.5f}; A + delta = {A + dens(M, 0.5):.5f}')
