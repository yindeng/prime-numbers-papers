"""Exp 212: local factors of B in exp 197's exact per-N centring (random near pair), averaged over the near slot x.
Per odd prime l, slots x, x+d, x+e, x+d+e (near p = x, q = x+d; far N-q = x+e, N-p = x+d+e), c = 1[l | N], N = 2x+d+e.
  mu(c) = l/(l-1) if c else l(l-2)/(l-1)^2        (exp 197's per-slot conditional mean factor, non-own primes)
  T4  = (l/(l-1))^4 1[all four slots != 0]
  T3a = (l/(l-1))^3 1[x, x+d, x+e != 0] mu(c);   T3b = (l/(l-1))^3 1[x, x+d, x+d+e != 0] mu(c)
  T2  = (l/(l-1))^2 1[x, x+d != 0] mu(c)^2
  Tb  = (l/(l-1))^2 1[x, x+d != 0] Rb,  Rb = (l/(l-1))^2 if c else (l/(l-1))^2 (l-1-n)/(l-1), n = 1 if l | d else 2
        (exp 197's pair model: the far pair given c and the actual near residues)
F' = (bookkeeping - k-resolved) = 16 [prod Tb - prod T4 + prod T3a + prod T3b - 2 prod T2].
For the e-profile (average over x and d, given l | e or not) and the diagonal profile (e = d + 2t, average over x and d, given
l | t or not), each term's local average is (A_no, A_yes). Exact by enumeration for l <= LB; for larger l by the closed
forms below, obtained by fitting quadratic polynomials in l to the enumerated counts (checked on held-out primes)."""
import numpy as np
from fractions import Fraction

TERMS = ('b', '4', '3a', '3b', '2')
def avg_enum(l, prof, yes):
    x = np.arange(l)[:, None]; d = np.arange(l)[None, :]
    e = (np.zeros_like(d) if yes else np.ones_like(d)) if prof == 'e' else (d + (0 if yes else 2)) % l
    e = np.broadcast_to(e, (l, l)); x = np.broadcast_to(x, (l, l)); d = np.broadcast_to(d, (l, l))
    s0, s1, s2, s3 = x % l != 0, (x + d) % l != 0, (x + e) % l != 0, (x + d + e) % l != 0
    c = (2 * x + d + e) % l == 0; dz = d % l == 0
    L = l / (l - 1.0); mu = np.where(c, L, l * (l - 2.0) / (l - 1.0) ** 2)
    Rb = np.where(c, L * L, L * L * (l - 1 - np.where(dz, 1, 2)) / (l - 1.0))
    T = {'4': L ** 4 * (s0 & s1 & s2 & s3), '3a': L ** 3 * (s0 & s1 & s2) * mu, '3b': L ** 3 * (s0 & s1 & s3) * mu,
         '2': L * L * (s0 & s1) * mu * mu, 'b': L * L * (s0 & s1) * Rb}
    return {k: float(v.mean()) for k, v in T.items()}

def avg_mean(l):
    """mean over x, d, e of each term (for the exact mean subtraction)."""
    out = {k: 0.0 for k in TERMS}
    for e0 in range(l):
        x = np.arange(l)[:, None]; d = np.arange(l)[None, :]; e = np.full((l, l), e0)
        x = np.broadcast_to(x, (l, l)); d = np.broadcast_to(d, (l, l))
        s0, s1, s2, s3 = x % l != 0, (x + d) % l != 0, (x + e) % l != 0, (x + d + e) % l != 0
        c = (2 * x + d + e) % l == 0; dz = d % l == 0; L = l / (l - 1.0); mu = np.where(c, L, l * (l - 2.0) / (l - 1.0) ** 2)
        Rb = np.where(c, L * L, L * L * (l - 1 - np.where(dz, 1, 2)) / (l - 1.0))
        T = {'4': L ** 4 * (s0 & s1 & s2 & s3), '3a': L ** 3 * (s0 & s1 & s2) * mu, '3b': L ** 3 * (s0 & s1 & s3) * mu,
             '2': L * L * (s0 & s1) * mu * mu, 'b': L * L * (s0 & s1) * Rb}
        for k, v in T.items(): out[k] += float(v.sum())
    return {k: v / l ** 3 for k, v in out.items()}

if __name__ == '__main__':
    for prof in ('e', 'd'):
        print(f'profile {prof}: l * (A_yes/A_no - 1) at large l (pole order c), and A_no - 1 scaled by l^2')
        for l in (101, 1009, 4001):
            ay, an = avg_enum(l, prof, True), avg_enum(l, prof, False)
            print(f'  l={l}: ' + '  '.join(f'{k}: c~{l * (ay[k] / an[k] - 1):+.3f} (A_no-1)l^2 {l * l * (an[k] - 1):+.2f}' for k in TERMS))
    for l in (3, 5, 7, 101):
        m = avg_mean(l); print(f'mean l={l}: ' + ', '.join(f'{k} {v:.6f}' for k, v in m.items()), ' b-4+3a+3b-2*2 =', round(m['b'] - m['4'] + m['3a'] + m['3b'] - 2 * m['2'], 12))
