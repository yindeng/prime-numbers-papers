# Check (mn:quad): sum_t alpha(t) Phi(t) = sum_{d1|delta} a(d1) sum_{xi in Q} beta(xi) Phi(t(d1,xi)),
# exact rational arithmetic, random Phi, several delta (3|delta, 3 !| delta, delta with several primes).
import random, sys
from common import *

random.seed(1)


def run(delta, y):
    P = [p for p in primes_upto(y) if p % 2]
    Pp = [p for p in P if delta % p]
    # enumerate T: each prime -> none / e1 / e2 / e3 (e2,e3 only if p !| delta)
    T = {}
    for choice in itertools.product(range(4), repeat=len(P)):
        ok = True
        e = [1, 1, 1]
        for p, c in zip(P, choice):
            if c == 0:
                continue
            if c >= 2 and delta % p == 0:
                ok = False
                break
            e[c - 1] *= p
        if ok:
            T[tuple(e)] = a_of(e[0], delta) * b_of(e[1], delta) * b_of(e[2], delta)
    Phi = {t: Fr(random.randint(-50, 50), random.randint(1, 9)) for t in T}
    lhs = sum(T[t] * Phi[t] for t in T)
    # quadruples: each p in Pp -> none/u/v/e2/e3 ; d1 | delta odd squarefree with primes in P
    Pd = [p for p in P if delta % p == 0]
    rhs = Fr(0)
    mult = {}
    for dch in itertools.product(range(2), repeat=len(Pd)):
        d1 = 1
        for p, c in zip(Pd, dch):
            if c:
                d1 *= p
        for choice in itertools.product(range(5), repeat=len(Pp)):
            x = [1, 1, 1, 1]
            for p, c in zip(Pp, choice):
                if c:
                    x[c - 1] *= p
            u, v, e2, e3 = x
            t = (d1 * u * v, e2, e3)
            assert t in T
            mult[t] = mult.get(t, 0) + 1
            beta = b_of(u, delta) * b_of(v, delta) * b_of(e2, delta) * b_of(e3, delta)
            rhs += a_of(d1, delta) * beta * Phi[t]
    # multiplicities 2^{omega(e1*)}
    for t in T:
        e1s = t[0] // gcd(t[0], delta)
        assert mult[t] == 2 ** omega(e1s), (t, mult[t])
    assert set(mult) == set(T)
    print(f"delta={delta:3d} y={y:3d} |T|={len(T):6d}  lhs-rhs = {lhs - rhs}")
    assert lhs == rhs
    # variables: Q, r0, r+, r- in terms of (d1,xi) -- checked inside phase test


for delta, y in [(1, 13), (2, 13), (3, 13), (5, 13), (15, 17), (21, 13), (105, 17), (9, 13), (4, 17)]:
    run(delta, y)
print("quad identity OK")
