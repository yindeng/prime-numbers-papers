#!/usr/bin/env python3
"""R6 experiment 3 (task A(1)): Lemma K when the numerator a shares primes with q_i, i >= 1
(including q_i | a and q_1...q_l | a), in a regime where the right side of (K*) is NON-trivial
for l = 1, 2.  S(a;q;I) = sum_{n in I, (n,q)=1} e(a nbar/q), brute force with exact residues.
Also Lemma D (one differencing step) with q | a, small moduli, brute force.
"""
import math, random
import numpy as np
from sympy import nextprime, gcd, factorint, mod_inverse

random.seed(6)

def S_max(a, q, start, N):
    """max over prefixes I' = [start, x] (x <= start+N) of |S(a;q;I')|; returns (max, value at full)"""
    n = np.arange(start, start + int(N) + 1, dtype=np.int64)
    ok = np.ones(len(n), dtype=bool)
    for p in factorint(q):
        ok &= (n % p != 0)
    n = n[ok]
    # inverse mod q via CRT over the primes of q (q squarefree)
    ph = np.zeros(len(n))
    for p in factorint(q):
        p = int(p); qp = q // p
        # a nbar / q = sum_p (a * inv(qp) mod p) * inv(n) mod p / p
        coef = (a % p) * int(mod_inverse(qp % p, p)) % p
        if coef == 0: continue
        invtab = np.zeros(p, dtype=np.int64)
        if p < 2000000:
            # table of inverses mod p
            invtab[1] = 1
            for i in range(2, p):
                invtab[i] = (-(p // i) * invtab[p % i]) % p
        ph += ((coef * invtab[n % p]) % p) / p
    z = np.exp(2j * np.pi * ph)
    cs = np.cumsum(z)
    return float(np.abs(cs).max()), abs(cs[-1]), len(n)

def rhsK(a, qs, N):
    l = len(qs) - 1
    q0 = qs[0]
    cl = 2 ** (1.5 * l + 1)
    w0 = len(factorint(q0))
    t = 0.0
    for j in range(1, l + 1):
        K = math.floor(N / qs[l - j + 1]); assert K >= 1
        t += 2 * N * K ** (-2.0 ** (-j))
    br = 0.5 * cl ** w0 * math.sqrt(gcd(a, q0)) * (q0 ** -0.5 + q0 ** 0.5 * (1 + math.log(q0)) / N)
    return t + 2 * N * br ** (2.0 ** (-l))

print("Lemma K with gcd(a, q_i) > 1 for i >= 1")
worst = 0
cases = []
q0 = int(nextprime(600000))
for (qs, N) in [((q0, 3 * 5), 4_000_000), ((q0, 7 * 11), 6_000_000), ((q0, 3, 5), 5_000_000), ((q0, 15, 7), 6_000_000),
                ((int(nextprime(150000)), 21), 3_000_000)]:
    q = 1
    for x in qs: q *= x
    rest = q // qs[0]
    for label, a in [("(a,q)=1", 2), ("q_1..q_l | a", rest * 2), ("q_l | a", qs[-1] * 2), ("p | a for one p | q_1", int(list(factorint(qs[1]))[0]) * 2),
                     ("a = 0 mod q0 only", qs[0])]:
        start = random.randrange(1, q)
        mx, full, cnt = S_max(a, q, start, N)
        r = rhsK(a, qs, N)
        worst = max(worst, mx / r)
        print("  q=%s N=%d  %-22s  max|S|=%10.1f  (#terms %d)  RHS(K*)=%10.1f  ratio=%.4f  %s"
              % ("*".join(map(str, qs)), N, label, mx, cnt, r, mx / r, "nontrivial" if r < N else "trivial"))
        assert mx <= r
print("worst ratio", worst)

# Lemma D with q | a (phase modulo q trivial; only the indicator (m,q)=1 is q-periodic)
print("Lemma D, brute force, a = 0 mod q and general a")
def U(a, Q, shifts, Jset):
    s = 0
    for m in Jset:
        ok = True; R = 0
        for (t, e) in shifts:
            if gcd(m + t, Q) != 1: ok = False; break
            R += e * int(mod_inverse((m + t) % Q, Q)) if Q > 1 else 0
        if ok: s += np.exp(2j * np.pi * ((a * R) % Q) / Q)
    return s
wD = 0
for trial in range(300):
    Qp = random.choice([1, 7, 11, 13, 55, 91, 143])
    q = random.choice([3, 5, 15, 17, 21])
    if gcd(Qp, q) != 1: continue
    Q = Qp * q
    D = random.choice([1, 2])
    shifts = [(random.randrange(0, 40), random.choice([1, -1])) for _ in range(D)]
    a = random.choice([q * random.randrange(1, Qp + 1), random.randrange(0, Q), 0])
    lenJ = random.randrange(q, 6 * q + 30)
    J0 = random.randrange(0, Q)
    Jset = list(range(J0, J0 + lenJ))
    N = lenJ - 1 if lenJ - 1 >= q else q
    K = random.randrange(1, int(N // q) + 1)
    lhs = abs(U(a, Q, shifts, Jset)) ** 2
    rhs = 4 * N * N / K
    qbar = int(mod_inverse(q % Qp, Qp)) if Qp > 1 else 0
    for kap in range(-K + 1, K):
        if kap == 0: continue
        sh2 = shifts + [(t + kap * q, -e) for (t, e) in shifts]
        Jk = [m for m in Jset if (m + kap * q) in set(Jset)]
        rhs += 2 * N / K * (1 - abs(kap) / K) * abs(U(a * qbar, Qp, sh2, Jk))
    wD = max(wD, lhs / rhs)
    assert lhs <= rhs * (1 + 1e-9)
print("Lemma D worst LHS/RHS = %.4f over random cases (incl. q | a, a = 0)" % wD)
