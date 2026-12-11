"""Exp 211 exploration: 'half the value at the aligned point' prediction for small d (3 not dividing d, no prime > z
dividing d): C_d(E) ~ (1/2) [m4 truncated to moduli Q <= E/2, evaluated at e = 0, minus its mean]. Per prime l the
truncated value is mean * sum_{Q <= X} prod_{l | Q} rho(l), rho = value(e=0)/mean - 1:
  all pieces, 5 <= l <= z: rho4 = s(2,4)/s(2,2)^2 - 1;  l = 3 (3 not dividing d): rho = 2;
  l > z: P4 rho4; P3a, P3b rho3 = s(2,3)/s(2,2) - 1; P2 no large primes.
Usage: python3 diagpt211.py Z X"""
import sys, math
import numpy as np
sys.path.insert(0, '../../lib')
from primelab.sieve import primes_upto
from primelab.paracount import generic_logs
def s(l, nu, n): return (1 - nu / l) / (1 - 1 / l) ** n
z, X = int(sys.argv[1]), int(float(sys.argv[2]))
G = {k: math.exp(v) for k, v in generic_logs(z).items()}; k2 = G['G2L']
S2s = s(3, 2, 2) * np.prod([s(l, 2, 2) for l in primes_upto(z)[2:]]); Sbar = 16 * S2s ** 2
r4 = np.ones(X + 1); r3 = np.ones(X + 1); r2 = np.ones(X + 1)
for l in primes_upto(X):
    l = int(l)
    if l == 2: r4[::2] = 0; r3[::2] = 0; r2[::2] = 0; continue
    if l == 3: f4 = f3 = f2 = 2.0
    elif l <= z: f4 = f3 = f2 = s(l, 2, 4) / s(l, 2, 2) ** 2 - 1
    else: f4 = s(l, 2, 4) / s(l, 2, 2) ** 2 - 1; f3 = s(l, 2, 3) / s(l, 2, 2) - 1; f2 = 0.0
    r4[::l] *= f4; r3[::l] *= f3; r2[::l] *= f2
    if l * l <= X: r4[::l * l] = 0; r3[::l * l] = 0; r2[::l * l] = 0
r4[0] = r3[0] = r2[0] = 0
c4, c3, c2 = np.cumsum(r4) - 1, np.cumsum(r3) - 1, np.cumsum(r2) - 1     # Q > 1
Q = np.arange(X + 1, dtype=float); Q[0] = 1
t4, t3, t2 = np.cumsum((r4 / Q)[::-1])[::-1], np.cumsum((r3 / Q)[::-1])[::-1], np.cumsum((r2 / Q)[::-1])[::-1]   # sum_{Q' >= Q} r/Q'
for E in (1e3, 1e4, 1e5, 1e6, 3e6, 9e6, 3e7):
    x = int(E / 2)
    if x > X: break
    T4, T3, T2 = Sbar * k2 ** 2 * c4[x], Sbar * k2 * c3[x], Sbar * k2 * c2[x]
    U4, U3, U2 = Sbar * k2 ** 2 * x * t4[x + 1], Sbar * k2 * x * t3[x + 1], Sbar * k2 * x * t2[x + 1]   # Q > window: weight W/Q
    print(f'z={z} E={E:.0e}: C_pred = {0.5 * (T4 - 2 * T3 + T2):+9.3f}  with tail {0.5 * (T4 - 2 * T3 + T2) + (U4 - 2 * U3 + U2):+9.3f}  (tail truncated at Q <= {X})')
