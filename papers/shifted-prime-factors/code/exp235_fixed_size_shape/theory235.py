"""Exp 235: the extra-factor kernel and tail constant.

Over odd m, the HL weight C2 h(m) is multiplicative with local ratio (to random odd m) at s = 1:
    T_l(w) = 1 + (w - 1)/(l - 1)^2  (for Omega),   U_l(w) = l (l - 2 + w) / ((l - 1)(l - 1 + w))  (for omega).
So, at leading order, the generating functions satisfy  HL(w) = T(w) * base(w),  T = prod_{l >= 3} T_l:
Omega(p+2) =_d Omega(random odd number of the same size) + sum_l Bernoulli(1/(l-1)^2), independent.
Outputs: kernel t_j (coefficients of T), u_j (of U = prod U_l, signed), T(3) = R_inf (tail ratio), sum c_l.
usage: python3 theory235.py > theory235.txt"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto

D = 40
P = primes_upto(10 ** 7)[1:].astype(float)          # odd primes
c = 1.0 / (P - 1) ** 2
tail_c = 1.0 / (1e7 * np.log(1e7))                  # sum_{l > 1e7} 1/(l-1)^2 ~ 1/(X log X)


def kernel_T():
    # log T(w) = sum log(1 - c + c w); expand around w = 0 as power series by multiplying in log space:
    # use exact polynomial multiplication for l <= 1e4, then exp of series for the rest (c tiny).
    t = np.zeros(D); t[0] = 1.0
    small = c[P <= 1e4]
    for cl in small:
        t[1:] = (1 - cl) * t[1:] + cl * t[:-1]; t[0] *= (1 - cl)
    rest = c[P > 1e4].sum() + tail_c                    # remaining factor ~ exp(rest (w - 1)) (c^2 terms < 1e-12)
    e = np.array([np.exp(-rest) * rest ** j / math.factorial(j) if j < 30 else 0 for j in range(D)])
    return np.convolve(t, e)[:D]


def kernel_U():
    # U_l(w) = l(l-2+w)/((l-1)(l-1+w)) = a (1 + w/(l-2)) / (1 + w/(l-1)),  a = l(l-2)/(l-1)^2
    u = np.zeros(D); u[0] = 1.0
    for l in P[P <= 1e5]:
        a = l * (l - 2) / (l - 1) ** 2
        num = np.zeros(D); num[0] = 1; num[1] = 1 / (l - 2)
        den = np.array([(-1 / (l - 1)) ** j for j in range(D)])     # 1/(1 + w/(l-1))
        u = a * np.convolve(np.convolve(u, num)[:D], den)[:D]
    # l > 1e5: log U_l ~ (w - 1) / (l-1)^2 + O(w^2/l^2): same as T's tail
    rest = c[P > 1e5].sum() + tail_c
    e = np.array([np.exp(-rest) * rest ** j / math.factorial(j) if j < 30 else 0 for j in range(D)])
    return np.convolve(u, e)[:D]


if __name__ == '__main__':
    t = kernel_T(); u = kernel_U()
    print(provenance_line())
    print(f'# sum c_l (mean extra factors) = {c.sum() + tail_c:.10f};  C2 = prod(1 - c_l) = {np.exp(np.log1p(-c).sum() - tail_c):.10f}')
    Rinf = np.exp(np.log1p(2 * c).sum() + 2 * tail_c)
    print(f'# R_inf = T(3) = prod (1 + 2/(l-1)^2) = {Rinf:.8f}')
    print(f'# T(1) check (sum t) = {t.sum():.12f}; U(1) check = {u.sum():.12f}')
    print('# j  t_j (Omega kernel)  u_j (omega kernel, signed)')
    for j in range(D):
        print(f'{j} {t[j]:.12e} {u[j]:.12e}')
