"""Exp 499: two-cumulant model with the smooth pair sum B(h) = -h ln h / 2 + b h (b = (2 - gamma - ln 2pi)/2),
evaluated at large L to check the derived limits kappa_j -> 1/2 (all j) and c_V -> -ln 2pi.
c1 = h/L, c2 = (2 B(h) - h)/L^2; P_j from G(z) = exp(c1 (z-1) + c2 (z-1)^2/2). Sums over h = 1..60L."""
import math
import numpy as np
b = (2 - 0.5772156649015329 - math.log(2*math.pi))/2
print('# b=%.6f  limits: c_V=%.5f kappa_j=0.5' % (b, -math.log(2*math.pi)))
for L in [30, 100, 1e3, 1e4, 1e5, 1e6]:
    h = np.arange(1, int(60*L) + 1, dtype=float); u = 1/L
    B = -0.5*h*np.log(h) + b*h
    c1 = h*u; c2 = (2*B - h)*u*u
    E0 = -c1 + c2/2; E1 = c1 - c2; E2 = c2/2               # exponent coefficients in z
    G = [np.exp(E0)]
    for n in range(1, 7):
        acc = E1*G[n - 1] + (2*E2*G[n - 2] if n >= 2 else 0)
        G.append(acc/n)
    s = [g.sum() for g in G]
    cV = (u*u*((2*s[0] + 1)/u - L*L) - 1 + u*math.log(L))/u
    kap = [-j*u*(s[j]/u - L*L) for j in range(1, 7)]
    print('L=%g c_V=%.5f kappa=%s' % (L, cV, ' '.join('%.5f' % k for k in kap)))
