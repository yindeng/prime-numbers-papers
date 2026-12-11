"""Exp 304, L4: check Lambda(m) = lambda(m) * sum_{q|m} lambda(q) h(q), h = mu^2 * Lambda, for m <= 10^5."""
import math
M = 10**5
spf = list(range(M + 1))
for p in range(2, int(M**0.5) + 1):
    if spf[p] == p:
        for k in range(p * p, M + 1, p):
            if spf[k] == k: spf[k] = p
def fac(m):
    f = {}
    while m > 1: p = spf[m]; f[p] = f.get(p, 0) + 1; m //= p
    return f
lam = [0] * (M + 1); mu2 = [0] * (M + 1); Lam = [0.0] * (M + 1)
lam[1] = 1; mu2[1] = 1
for m in range(2, M + 1):
    f = fac(m); lam[m] = (-1) ** sum(f.values()); mu2[m] = int(all(e == 1 for e in f.values()))
    if len(f) == 1: Lam[m] = math.log(next(iter(f)))
h = [0.0] * (M + 1)
for d in range(1, M + 1):
    if Lam[d]:
        for k in range(d, M + 1, d):
            if mu2[k // d]: h[k] += Lam[d]
rhs = [0.0] * (M + 1)
for q in range(1, M + 1):
    if h[q]:
        w = lam[q] * h[q]
        for m in range(q, M + 1, q): rhs[m] += w
err = max(abs(Lam[m] - lam[m] * rhs[m]) for m in range(1, M + 1))
print(f"max |Lambda(m) - lambda(m) sum_q|m lambda(q) h(q)| over m <= {M}: {err:.2e}; h >= 0: {min(h[1:]) >= 0}")
