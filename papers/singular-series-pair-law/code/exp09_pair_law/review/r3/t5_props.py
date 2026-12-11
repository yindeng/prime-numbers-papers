# Brute-force checks of (mi:weil), (mi:count), (mi:centred) and of Propositions mi:prop:e2 (i)-(iii), mi:prop:u (i),(ii).
# (Lemma K0 is taken as given by the brief; here we test that it is *applied* correctly, including
# gcd(j,q)>1, a = v a'' in Prop. u, the exact cancellation of main terms, and non-squarefree / even n.)
import random
import numpy as np
from common import *

random.seed(5)
ODDP = [p for p in primes_upto(80) if p % 2]


def rs(avoid, kmax, kmin=0):
    ps = [p for p in ODDP if avoid % p]
    r = 1
    for p in random.sample(ps, random.randint(kmin, kmax)):
        r *= p
    return r


def Gamma(j, Q1, H):
    mu_j = min(H / Q1, 2 * Q1 / (pi ** 2 * H * j * j))
    return 3 * mu_j + Q1 / (pi ** 2 * H * j * j) + 1 / abs(j)


def kl_terms(a, q, lo, hi):
    """array over integers n in [lo,hi]: (coprime indicator, e(a nbar/q))"""
    ns = np.arange(lo, hi + 1)
    cop = np.array([gcd(int(n), q) == 1 for n in ns])
    ph = np.zeros(len(ns), dtype=complex)
    for i, n in enumerate(ns):
        if cop[i]:
            ph[i] = e(a * pow(int(n), -1, q) / q) if q > 1 else 1.0
    return ns, cop, ph


w_weil = w_count = w_cent = 0.0
w_e2_ii = w_e2_iii = w_u_i = w_u_ii = 0.0
ncase = 0
for trial in range(1500):
    delta = random.choice([1, 2, 3, 5, 15, 21, 105])
    d1 = random.choice([d for d in divisors(delta) if is_sqfree_odd(d)])
    u = rs(delta, 1)
    v = rs(delta * u, 1)
    e3 = rs(delta * u * v, 2)
    e2 = rs(delta * u * v * e3, 2)
    # ---------- Prop e2 ----------
    q = u * v * e3
    a2, _ = crt([((-(delta // d1)) % (u * v), u * v), ((-2 * delta * pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
    m = random.choice([1, 2, 3, 4, 9, 25, 6, 7, 45])
    while gcd(m, q) != 1:
        m = random.choice([1, 2, 4, 8, 16])
    # force gcd(j,q)>1 often
    j = random.choice([1, -1, 2, 3, 5, 7, 15, 21, -35, 105, q, 2 * q, random.randint(1, 200)])
    if j == 0:
        j = 1
    N1 = random.uniform(1, 3000)
    qt = d1 * q * m
    Q1 = qt * N1
    H = Q1 * 10 ** random.uniform(-2, 2)
    if H < 3 or Q1 < 2 * pi * abs(j) * delta:
        continue
    lo = int(np.ceil(N1 + random.uniform(0, N1 / 2)))
    hi = int(np.floor(2 * N1 - random.uniform(0, N1 / 2)))
    if hi < lo:
        continue
    a = (j * a2 * (pow(m, -1, q) if q > 1 else 0)) % q if q > 1 else 0
    assert gcd(a, q) == gcd(j, q)
    ns, cop, ph = kl_terms(a, q, lo, hi)
    # partial sums: K0 consequences on every initial segment (interval length = n - lo, real length up to N1)
    S = np.cumsum(ph)
    cnt = np.cumsum(cop)
    L = (ns - lo).astype(float)  # real length of [lo, n]
    om = omega(q)
    cq = ramanujan(q, j)
    assert ramanujan(q, a) == cq
    E_err = 2 ** om * sqrt(q / gcd(a, q)) * (1 + log(q))
    w_weil = max(w_weil, np.max(np.abs(S) / (L * gcd(a, q) / q + 2 ** om * sqrt(gcd(a, q) * q) * (1 + log(q)))))
    w_count = max(w_count, np.max(np.abs(cnt - L * phi(q) / q) / (2 ** om * (1 + log(q)))))
    w_cent = max(w_cent, np.max(np.abs(S - cq / phi(q) * cnt)) / (2 ** (om + 1) * sqrt(q) * (1 + log(q))))
    nn = ns.astype(float)
    wt = np.array([gj(j, qt * x, H) for x in nn]) / nn * np.exp(2j * pi * j * delta / (qt * nn))
    Theta = np.sum(wt * ph)
    Theta0 = np.sum(wt * (ph - cq / phi(q) * cop))
    G = Gamma(j, Q1, H)
    g = gcd(j, q)
    b_ii = G * (g / q + 2 ** om * sqrt(g * q) * (1 + log(q)) / N1)
    b_iii = G * 2 ** (om + 1) * sqrt(q) * (1 + log(q)) / N1
    w_e2_ii = max(w_e2_ii, abs(Theta) / b_ii)
    w_e2_iii = max(w_e2_iii, abs(Theta0) / b_iii)
    # ---------- Prop u ----------
    r = e2 * e3
    idv2 = pow(d1 * v, -1, e2) if e2 > 1 else 0
    idv3 = pow(d1 * v, -1, e3) if e3 > 1 else 0
    a1, _ = crt([((delta * idv2) % e2 if e2 > 1 else 0, e2), ((-delta * idv3) % e3 if e3 > 1 else 0, e3)])
    mm = random.choice([1, 2, 4, 3, 9, 5, 49])
    while gcd(mm, r * v) != 1:
        mm = random.choice([1, 2, 4, 8])
    qt = d1 * v * r * mm
    Q1 = qt * N1
    H = Q1 * 10 ** random.uniform(-2, 2)
    if H < 3:
        continue
    ns = np.arange(lo, hi + 1)
    cop = np.array([gcd(int(n), r * v) == 1 for n in ns])
    ph = np.zeros(len(ns), dtype=complex)
    for i, n in enumerate(ns):
        if cop[i]:
            ph[i] = e(j * a1 * pow(int(n) * mm, -1, r) / r) if r > 1 else 1.0
    nn = ns.astype(float)
    wt = np.array([gj(j, qt * x, H) for x in nn]) / nn
    Th = np.sum(wt * ph)
    cr = ramanujan(r, j)
    Th0 = np.sum(wt * (ph - cr / phi(r) * cop))
    G = Gamma(j, Q1, H)
    om = omega(r * v)
    b_i = G * (gcd(j, r) / r + 2 ** om * sqrt(r) * (1 + log(r * v)) / N1)
    b_ii2 = G * 2 ** (om + 1) * sqrt(r) * (1 + log(r * v)) / N1
    w_u_i = max(w_u_i, abs(Th) / b_i)
    w_u_ii = max(w_u_ii, abs(Th0) / b_ii2)
    ncase += 1

print(f"cases: {ncase}")
print(f"(mi:weil)    max ratio = {w_weil:.4f}")
print(f"(mi:count)   max ratio = {w_count:.4f}")
print(f"(mi:centred) max ratio = {w_cent:.4f}")
print(f"Prop e2 (ii)  max |Theta|/bound   = {w_e2_ii:.4f}")
print(f"Prop e2 (iii) max |Theta^o|/bound = {w_e2_iii:.4f}")
print(f"Prop u  (i)   max |Theta_u|/bound   = {w_u_i:.4f}")
print(f"Prop u  (ii)  max |Theta_u^o|/bound = {w_u_ii:.4f}")
assert max(w_weil, w_count, w_cent, w_e2_ii, w_e2_iii, w_u_i, w_u_ii) <= 1
