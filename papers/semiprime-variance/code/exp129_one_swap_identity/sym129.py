"""Exp 129 P1: symbolic check that the theta^(c+N) coefficients of 1 - V*_{z,z'} (exp 126 series, generalised) and of
Olshanski's one-point integral agree identically in (z, z'), N = 0..8 (both multiplied by Gamma(z)Gamma(z')Gamma(c+N+1)/Gamma(t))."""
import sympy as sp

z, w = sp.symbols('z w')
t = z * w
rf, fac, binom = sp.rf, sp.factorial, sp.binomial


def ours(N):
    # (-1)^N sum_{n+m=N} b_n C(z+w-2-n, m) (t)_m,  b_n = sum_{j+k=n} C(z-1,j) C(w-1,k) (-z)_j (-w)_k
    tot = 0
    for n in range(N + 1):
        m = N - n
        b = sum(binom(z - 1, j) * binom(w - 1, n - j) * rf(-z, j) * rf(-w, n - j) for j in range(n + 1))
        tot += b * binom(z + w - 2 - n, m) * rf(t, m)
    return (-1) ** N * tot


def olshanski(N):
    # sum_{m1+m2+m3=N} (1-z)_m1 (-z)_m1/m1! (1-w)_m2 (-w)_m2/m2! (t)_m3 (2-z-w+m1+m2)_m3/m3!
    tot = 0
    for m1 in range(N + 1):
        for m2 in range(N + 1 - m1):
            m3 = N - m1 - m2
            tot += (rf(1 - z, m1) * rf(-z, m1) / fac(m1) * rf(1 - w, m2) * rf(-w, m2) / fac(m2)
                    * rf(t, m3) * rf(2 - z - w + m1 + m2, m3) / fac(m3))
    return tot


for N in range(9):
    d = sp.expand(sp.expand_func(ours(N)) - sp.expand_func(olshanski(N)))
    print(f'N={N}: difference = {sp.simplify(d)}')
