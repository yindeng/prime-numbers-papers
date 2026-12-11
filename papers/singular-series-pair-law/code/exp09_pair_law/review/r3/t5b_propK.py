# Prop mi:prop:e2 (iv): application of Lemma K (l = 1, 2, 3) -- brute force, including gcd(j,q0) > 1 and q_i = 1.
import random
import numpy as np
from common import *
random.seed(6)
ODDP = [p for p in primes_upto(120) if p % 2]

def Gamma(j, Q1, H):
    mu_j = min(H / Q1, 2 * Q1 / (pi ** 2 * H * j * j))
    return 3 * mu_j + Q1 / (pi ** 2 * H * j * j) + 1 / abs(j)

worst = {1: 0.0, 2: 0.0, 3: 0.0}
worstS = {1: 0.0, 2: 0.0, 3: 0.0}
n_nontrivial = 0
for trial in range(1200):
    l = random.choice([1, 2, 3])
    delta = random.choice([1, 2, 3, 5, 15])
    ps = [p for p in ODDP if delta % p]
    k = random.randint(l, l + 3)
    fac = random.sample(ps, k)
    random.shuffle(fac)
    # q = u v e3 : assign primes to u, v, e3; and independently to q0..ql
    parts = [1, 1, 1]
    qs = [1] * (l + 1)
    for p in fac:
        parts[random.randrange(3)] *= p
        # small primes to q_1..q_l, larger to q0 preferentially
        idx = random.randrange(l + 1) if p > 30 else random.randrange(1, l + 1)
        qs[idx] *= p
    u, v, e3 = parts
    q = u * v * e3
    d1 = random.choice([d for d in divisors(delta) if is_sqfree_odd(d)])
    a2, _ = crt([((-(delta // d1)) % (u * v), u * v), ((-2 * delta * pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
    m = random.choice([1, 2, 4, 8])
    N1 = random.uniform(max(qs[1:]) * 1.0, max(qs[1:]) * 400.0)
    N1 = min(N1, 60000)
    if any(floor(N1 / qi) < 1 for qi in qs[1:]):
        continue
    j = random.choice([1, -1, 2, 3, 5, 7, 11, 35, qs[0], random.randint(1, 100)])
    qt = d1 * q * m
    Q1 = qt * N1
    H = Q1 * 10 ** random.uniform(-2, 2)
    if H < 3 or Q1 < 2 * pi * abs(j) * delta:
        continue
    lo, hi = int(np.ceil(N1)), int(np.floor(2 * N1))
    a = (j * a2 * pow(m, -1, q)) % q
    ns = np.arange(lo, hi + 1)
    inv = np.array([pow(int(n), -1, q) if gcd(int(n), q) == 1 else -1 for n in ns])
    cop = inv >= 0
    ph = np.where(cop, np.exp(2j * pi * ((a * inv.astype(object)) % q).astype(float) / q), 0)
    nn = ns.astype(float)
    th = pi * H * j / (qt * nn)
    wt = (H / (qt * nn)) * (np.sin(th) / th) ** 2 / nn * np.exp(2j * pi * j * delta / (qt * nn))
    Theta = np.sum(wt * ph)
    q0 = qs[0]
    Ks = [floor(N1 / qi) for qi in qs[1:]]            # K_1..K_l
    cl = 2 ** (1.5 * l + 1)
    lam = cl ** omega(q0) * sqrt(gcd(j, q0)) * (1 + log(q0))
    brace = sum(Ks[l - i] ** (-2.0 ** (-i)) for i in range(1, l + 1)) + (lam * (sqrt(q0) / N1 + 1 / sqrt(q0))) ** (2.0 ** (-l))
    bound = 2 * Gamma(j, Q1, H) * brace
    worst[l] = max(worst[l], abs(Theta) / bound)
    # Lemma K itself on the full dyadic interval and on all initial segments
    S = np.abs(np.cumsum(ph)).max()
    worstS[l] = max(worstS[l], S / (2 * N1 * brace))
    if brace < 0.5:
        n_nontrivial += 1
print("max |Theta| / bound(iv) by l:", {k_: round(v_, 4) for k_, v_ in worst.items()})
print("max |S(a;q;I')| / (Lemma K bound) by l:", {k_: round(v_, 4) for k_, v_ in worstS.items()}, " cases with nontrivial bound:", n_nontrivial)
assert max(worst.values()) <= 1 and max(worstS.values()) <= 1
