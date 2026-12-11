"""Exp 307 theory (no data except lambda(m) for m <= 100, from sympy).  Writes theory307.txt.  Usage: python3 theory307.py
fwd_y(n) = (-1)^{# prime factors <= y}, rev_y(n) = (-1)^{# prime factors > y}, lambda = fwd * rev;  y = x^{1/u} or y = x/K.
Reverse dial (leading order, Poisson-Dirichlet / Buchstab):  g(u) = mean of rev,  u g'(u) = -2 g(u-1),  g = 1 on [0, 1].
Forward dial (leading order):  mean of fwd ~ zeta(2) u^2 h'(u) / log^2 x,  where L{h}(w) = exp(2 E1(w)), i.e.
    h = delta_0 + h_c,  u h_c(u) = 2 [ 1_{u>1} + int_0^{u-1} h_c ],  so h_c = 2/u on (1, 2]  ->  plateau -2 zeta(2).
  (from sum fwd n^-s = zeta(2s)/zeta(s) prod_{p>y} (1+p^-s)/(1-p^-s),  zeta(2s)/zeta(s) ~ zeta(2)(s-1),  sum_{p>y} p^-s ~ E1((s-1) log y).)
Plateau with the next order (1 < u <= 2, exact identity sum fwd = L(x) + 2 sum_{m <= x/y} lambda(m)(pi(x/m) - pi(y)), pi(t) ~ t/log t (1 + 1/log t)):
    mean * log^2 x  ~  2 c1 + 2 (c2 + 2 c1)/log x,  c1 = sum lambda(m) log m / m = -zeta(2),  c2 = sum lambda(m) log^2 m / m = 2(2 zeta'(2) - gamma zeta(2)).
Top end y = x/K (exact identity as above with m <= K):  mean * log x ~ B(K) + D(K)/log x,
    B(K) = 2 sum_{m<=K} lambda(m)(1/m - 1/K),  D(K) = 2 sum_{m<=K} lambda(m)((log m + 1)/m - (log K + 1)/K).
Fixed small y (u -> infinity):  mean of fwd -> prod_{p<=y} (p-1)/(p+1)."""
import os, sys, math
import numpy as np, mpmath as mp, sympy
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
Z2 = math.pi ** 2 / 6
c1 = -Z2; c2 = 2 * (2 * float(mp.zeta(2, derivative=1)) - float(mp.euler) * Z2)
du = 1e-4; U = np.arange(0, 12 + du, du)
g = np.ones_like(U); hc = np.zeros_like(U); I = np.zeros_like(U)        # I = cumulative integral of h_c
for i in range(1, len(U)):
    u = U[i]
    if u > 1:
        j = int(round((u - 1) / du))
        g[i] = g[i - 1] + du * (-2 * g[j] / u)          # Euler step (fine grid)
        hc[i] = 2 * (1 + I[j]) / u
    I[i] = I[i - 1] + du * hc[i]
hp = np.gradient(hc, du)
def at(arr, u): return float(arr[int(round(u / du))])
def lam(m): return (-1) ** sum(sympy.factorint(m).values())
out = [provenance_line(), f"# c1 = {c1:.6f}, c2 = {c2:.6f}, plateau next-order coefficient (c2+2c1)/c1 = {(c2 + 2 * c1) / c1:.4f}"]
UG = [1.25, 1.5, 1.75, 2.25, 2.5, 3, 4, 5, 6, 8, 10]
for u in UG:
    out.append(f"DIAL u={u:g} g_rev={at(g, u):+.6f} F_fwd_lead={Z2 * u * u * (at(hp, u - 1e-3) if abs(u - round(u)) < 1e-9 else at(hp, u)):+.6f}")
for X in (10 ** 9, 10 ** 10, 10 ** 11):
    L = math.log(X); out.append(f"PLATEAU x={X} F_fwd_pred={2 * c1 + 2 * (c2 + 2 * c1) / L:+.6f} (leading {2 * c1:+.6f})")
for K in (2, 3, 5, 10, 30, 100):
    B = 2 * sum(lam(m) * (1 / m - 1 / K) for m in range(1, K + 1))
    D = 2 * sum(lam(m) * ((math.log(m) + 1) / m - (math.log(K) + 1) / K) for m in range(1, K + 1))
    out.append(f"KCURVE K={K} B={B:+.6f} D={D:+.6f}")
for y in (10, 100):
    pr = 1.0
    for p in sympy.primerange(2, y + 1): pr *= (p - 1) / (p + 1)
    out.append(f"FIXEDY y={y} mean_fwd_limit={pr:+.6f}")
open('theory307.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))
