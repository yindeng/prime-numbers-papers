# Lemma mn:lem:phase (i),(ii),(iii) with the explicit a_1,a_2,a_3 (exact, in Q/Z), unit property,
# and Lemma m3:lem:mean: means over the classes c' of Lemma rs:lem:avg(ii), A_bullet = mean of E(c';Q)
# (A_bullet computed from definition (rs:A)), and the truncated expansions with |theta| <= 1.
import random
from common import *

random.seed(3)
ODDP = [p for p in primes_upto(60) if p % 2]


def rand_sqfree(avoid, maxfac=2, allow_one=True):
    ps = [p for p in ODDP if avoid % p]
    kmin = 0 if allow_one else 1
    k = random.randint(kmin, maxfac)
    ch = random.sample(ps, k)
    r = 1
    for p in ch:
        r *= p
    return r


def frac1(x):
    return x - floor(x)


def phase_test(ntr=3000):
    cnt = 0
    for _ in range(ntr):
        delta = random.choice([1, 2, 3, 4, 5, 6, 9, 15, 21, 35, 45, 105, 7, 10])
        od = [d for d in divisors(delta) if is_sqfree_odd(d)]
        d1 = random.choice(od)
        u = rand_sqfree(delta)
        v = rand_sqfree(delta * u)
        e2 = rand_sqfree(delta * u * v)
        e3 = rand_sqfree(delta * u * v * e2)
        e1 = d1 * u * v
        Q = e1 * e2 * e3
        c, M = crt([(0, e1), (delta % e2, e2), ((-delta) % e3, e3)])
        assert M == Q
        j = random.randint(-40, 40)
        # (i)
        q = u * v * e3
        a2, _ = crt([((-(delta // d1)) % (u * v), u * v), ((-2 * delta * pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
        assert gcd(a2, q) == 1
        inv = pow(e2, -1, q) if q > 1 else 0
        lhs = Fr(j * c, Q)
        rhs = Fr(j * delta, Q) + Fr(j * a2 * inv, q)
        assert (lhs - rhs).denominator == 1, ("(i)", delta, d1, u, v, e2, e3, j)
        # (ii)
        qp = u * v * e2
        a3, _ = crt([((delta // d1) % (u * v), u * v), ((2 * delta * pow(d1, -1, e2)) % e2 if e2 > 1 else 0, e2)])
        assert gcd(a3, qp) == 1
        inv3 = pow(e3, -1, qp) if qp > 1 else 0
        rhs = Fr(-j * delta, Q) + Fr(j * a3 * inv3, qp)
        assert (lhs - rhs).denominator == 1, ("(ii)", delta, d1, u, v, e2, e3, j)
        # (iii)
        r = e2 * e3
        idv2 = pow(d1 * v, -1, e2) if e2 > 1 else 0
        idv3 = pow(d1 * v, -1, e3) if e3 > 1 else 0
        a1, _ = crt([((delta * idv2) % e2 if e2 > 1 else 0, e2), ((-delta * idv3) % e3 if e3 > 1 else 0, e3)])
        assert gcd(a1, r) == 1
        invu = pow(u, -1, r) if r > 1 else 0
        rhs = Fr(j * a1 * invu, r)
        assert (lhs - rhs).denominator == 1, ("(iii)", delta, d1, u, v, e2, e3, j)
        # (iii) with u,v exchanged
        idu2 = pow(d1 * u, -1, e2) if e2 > 1 else 0
        idu3 = pow(d1 * u, -1, e3) if e3 > 1 else 0
        a1p, _ = crt([((delta * idu2) % e2 if e2 > 1 else 0, e2), ((-delta * idu3) % e3 if e3 > 1 else 0, e3)])
        invv = pow(v, -1, r) if r > 1 else 0
        assert (lhs - Fr(j * a1p * invv, r)).denominator == 1
        cnt += 1
    print(f"phase lemma: {cnt} random cases OK (all of (i),(ii),(iii), units)")


def A_def(bullet, d1, es, e2, e3, delta, H):
    # definition (rs:A)
    if bullet == 0:
        n, r, x = d1 * es, e2 * e3, 0
    elif bullet == 1:
        n, r, x = d1 * e2, es * e3, delta
    else:
        n, r, x = d1 * e3, es * e2, -delta
    return sum(mu(f) * E_fn(x, n * f, H) for f in divisors(r)) / phi(r), n, r, x


def mean_test(ntr=250):
    worst_theta = 0.0
    cnt = 0
    for _ in range(ntr):
        delta = random.choice([1, 2, 3, 5, 6, 15, 21])
        od = [d for d in divisors(delta) if is_sqfree_odd(d)]
        d1 = random.choice(od)
        u = rand_sqfree(delta, 1)
        v = rand_sqfree(delta * u, 1)
        e2 = rand_sqfree(delta * u * v, 2)
        e3 = rand_sqfree(delta * u * v * e2, 1)
        es = u * v
        e1 = d1 * es
        Q = e1 * e2 * e3
        if Q > 40000:
            continue
        H = random.choice([Q * random.uniform(0.05, 3.0), random.uniform(3, 500)])
        c, _ = crt([(0, e1), (delta % e2, e2), ((-delta) % e3, e3)])
        for bullet in (0, 1, 2):
            A, n, r, x = A_def(bullet, d1, es, e2, e3, delta, H)
            # classes c' mod Q: c' = x mod n, (c'-x, r) = 1
            cls = [cp for cp in range(Q) if (cp - x) % n == 0 and gcd(cp - x, r) == 1]
            assert len(cls) == phi(r)
            assert c in cls
            Amean = sum(E_fn(cp, Q, H) for cp in cls) / len(cls)
            assert abs(A - Amean) < 1e-9, ("A=mean", A, Amean)
            for j in [1, -1, 2, 3, -5, 6, 15, 30, 7]:
                mean = sum(e(j * cp / Q) for cp in cls) / len(cls)
                sg = {0: 0, 1: 1, 2: -1}[bullet]
                formula = e(sg * j * delta / Q) * ramanujan(r, j) / phi(r)
                assert abs(mean - formula) < 1e-9, ("mean", bullet, j, mean, formula)
            # truncated expansion
            q = u * v * e3
            qp = u * v * e2
            rr = e2 * e3
            a2, _ = crt([((-(delta // d1)) % (u * v), u * v), ((-2 * delta * pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
            a3, _ = crt([((delta // d1) % (u * v), u * v), ((2 * delta * pow(d1, -1, e2)) % e2 if e2 > 1 else 0, e2)])
            idv2 = pow(d1 * v, -1, e2) if e2 > 1 else 0
            idv3 = pow(d1 * v, -1, e3) if e3 > 1 else 0
            a1, _ = crt([((delta * idv2) % e2 if e2 > 1 else 0, e2), ((-delta * idv3) % e3 if e3 > 1 else 0, e3)])
            for J in (1, 3, 10, 50):
                tot = 0
                for j in list(range(-J, 0)) + list(range(1, J + 1)):
                    g = gj(j, Q, H)
                    if bullet == 0:
                        ph = e(j * a1 * (pow(u, -1, rr) if rr > 1 else 0) / rr) - ramanujan(rr, j) / phi(rr)
                    elif bullet == 1:
                        ph = e(j * delta / Q) * (e(j * a2 * (pow(e2, -1, q) if q > 1 else 0) / q) - ramanujan(q, j) / phi(q))
                    else:
                        ph = e(-j * delta / Q) * (e(j * a3 * (pow(e3, -1, qp) if qp > 1 else 0) / qp) - ramanujan(qp, j) / phi(qp))
                    tot += g * ph
                diff = E_fn(c, Q, H) - A - tot
                theta = abs(diff) / (4 * Q / (pi ** 2 * H * J))
                worst_theta = max(worst_theta, theta)
                assert theta <= 1 + 1e-9, (theta, bullet, J)
        cnt += 1
    print(f"mean lemma: {cnt} random cases OK; max |theta| observed = {worst_theta:.4f}")


phase_test()
mean_test()
