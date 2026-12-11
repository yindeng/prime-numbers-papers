"""Exp 133 check: line amplitudes a_q of z^Omega measured on integers [1e9, 1e9 + 8e6) against the registered rule.
emp = mean(f(n) c_q(n))/phi(q)/mean(f); noise ~ sqrt(q mean|f|^2/N)/|mean f|. Run after the pre-registration."""
import sys, math, itertools
sys.path.insert(0, '.')
import numpy as np
from sympy import primerange, factorint, totient
from sd133 import lambdas
x0, N = 10**9, 8 * 10**6
n = np.arange(x0, x0 + N, dtype=np.int64); r = n.copy(); om = np.zeros(N, np.int8)
for p in primerange(2, int(math.isqrt(x0 + N)) + 2):
    i = (-x0) % p
    while True:
        idx = np.arange(i, N, p); idx = idx[r[idx] % p == 0]
        if len(idx) == 0: break
        r[idx] //= p; om[idx] += 1
        if p > 50: 
            # repeat only for higher powers
            pass
om += (r > 1)
L = math.log(x0 + N / 2)
for z in [0.5, 1j, 0.5 + 0.5j]:
    f = np.power(complex(z), om.astype(float)); mhat = f.mean()
    lam = [complex(l) for l in lambdas(z)]
    m = lambda Ly: Ly ** (z - 1) * sum(l * (Ly ** -k + (z - 1 - k) * Ly ** (-k - 1)) for k, l in enumerate(lam))
    for q in [2, 3, 4, 5, 6, 8, 9, 12, 30]:
        g = np.gcd(n, q); cq = np.zeros(N)
        for d in [d for d in range(1, q + 1) if q % d == 0]:
            mu = 0 if any(e > 1 for e in factorint(q // d).values()) else (-1) ** len(factorint(q // d))
            cq += mu * d * (n % d == 0)
        emp = (f * cq).mean() / totient(q) / mhat
        opts = []
        for p, e in factorint(q).items():
            u = z / p; c = 1 - u; o = [((e - 1) * math.log(p), -c * u ** (e - 1) / (p - 1))] + [(k * math.log(p), c * u ** k) for k in range(e, e + 40)]
            opts.append(o)
        th = sum(np.prod([w for _, w in ch]) * m(L - sum(t for t, _ in ch)) / m(L) for ch in itertools.product(*opts) if L - sum(t for t, _ in ch) >= 3)
        err = math.sqrt((abs(f) ** 2).mean() / N) * math.sqrt(q) / abs(mhat)
        print(f'z={z} q={q}: integers {complex(emp):.5f}   rule {complex(th):.5f}   (noise ~{err:.5f})')
