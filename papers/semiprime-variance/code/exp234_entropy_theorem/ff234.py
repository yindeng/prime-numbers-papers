"""Exp 234: large-q function-field covariance of primes with 'exactly k irreducible factors' (Rodgers Thm 3.1, polarised),
exact for finite n via the hook formula
   c_k(n, h) = n * q^-(h+1) * Cov(N_1, N_k) = (1/n) sum_{r=h+2}^{n-1} [t^(k-1)] P_r(t),
   P_r(t) = prod_{j=1}^{n-r-1} (1 + t/j) * prod_{i=1}^{r} (1 - t/i),
against the limit c_k(theta) = [w^(k-1)] G(w), G(w) = (sin pi w / pi w) int_theta^1 ((1-u)/u)^w du, theta = (h+1)/n.
Cross-check: c_k from a direct sum over ALL partitions of hat a_lambda(1) hat a_lambda(k) at n = 24 (exact rationals).
usage: python3 ff234.py"""
import os, sys
from fractions import Fraction as Fr
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
mp.mp.dps = 30
K = 5


def polymul(a, b):
    c = [Fr(0)] * K
    for i, x in enumerate(a):
        if x:
            for j in range(K - i): c[i + j] += x * b[j]
    return c


def c_exact(n, h):
    tot = [Fr(0)] * K
    for r in range(h + 2, n):
        P = [Fr(1)] + [Fr(0)] * (K - 1)
        for j in range(1, n - r): P = polymul(P, [Fr(1), Fr(1, j)] + [Fr(0)] * (K - 2))
        for i in range(1, r + 1): P = polymul(P, [Fr(1), Fr(-1, i)] + [Fr(0)] * (K - 2))
        tot = [a + b for a, b in zip(tot, P)]
    return [x / n for x in tot]          # index d = k - 1


def c_limit(th, D=4):
    th = mp.mpf(th)
    G = lambda w: mp.sinc(mp.pi * w) * mp.quad(lambda u: ((1 - u) / u) ** w, [th, 1])
    return [mp.diff(G, 0, d) / mp.factorial(d) for d in range(D)]


def partitions(n, m=None):
    m = n if m is None else m
    if n == 0: yield []; return
    for p in range(min(n, m), 0, -1):
        for rest in partitions(n - p, p): yield [p] + rest


def a_hat(lam):
    """[t^k] prod (t + c)/h, k = 0..K-1, exact."""
    conj = [sum(1 for x in lam if x > j) for j in range(lam[0])]
    P = [Fr(1)] + [Fr(0)] * (K - 1)
    for i, row in enumerate(lam):
        for j in range(row):
            c = j - i; hk = row - j - 1 + conj[j] - i - 1 + 1
            P = polymul(P, [Fr(c, hk), Fr(1, hk)] + [Fr(0)] * (K - 2))
    return P


if __name__ == '__main__':
    print(provenance_line())
    n, h = 24, 6
    direct = [Fr(0)] * K
    for lam in partitions(n):
        if lam[0] <= n - h - 2:
            a = a_hat(lam)
            for k in range(1, K): direct[k] += a[1] * a[k]
    hook = c_exact(n, h)
    print('cross-check n=24, h=6: n * sum_{lambda_1 <= n-h-2} a(1) a(k) vs hook formula (exact rationals):')
    for k in range(1, K): print(f'  k={k}: {float(n * direct[k]):+.15f}  {float(hook[k - 1]):+.15f}  equal: {n * direct[k] == hook[k - 1]}')
    print('\n theta    n     c_1          c_2          c_3          c_4        n*(c_2 - lim)')
    for th in (0.2, 0.3, 0.5):
        lim = c_limit(th)
        for n in (50, 100, 200, 400, 800):
            h = round(th * n) - 1
            c = c_exact(n, h)
            print(f' {th:.1f}  {n:4d}  ' + '  '.join(f'{float(x):+.8f}' for x in c[:4]) + f'   {n * (float(c[1]) - float(lim[1])):+.4f}', flush=True)
        print(f' {th:.1f}  lim   ' + '  '.join(f'{float(x):+.8f}' for x in lim) + f'   (H = {float(-th * mp.log(th) - (1 - th) * mp.log(1 - th)):.8f})')
