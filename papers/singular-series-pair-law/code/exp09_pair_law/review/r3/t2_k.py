# Lemma mn:lem:k: the function k, the convolution identity, part (ii) with coprimality, part (i) numerically.
import random
from common import *

random.seed(2)


def binf(e, delta):
    if e % 2 == 0:
        return Fr(0)
    f = factor(e)
    if any(x > 1 for x in f.values()):
        return Fr(0)
    r = Fr(1)
    for p in f:
        if delta % p == 0:
            return Fr(0)
        r *= Fr(1, p - 4)
    return r


def k_fn(m, delta):
    r = Fr(1)
    for q, ex in factor(m).items():
        bq = binf(q, delta)
        if ex == 1:
            r *= bq - Fr(1, q)
        elif ex == 2:
            r *= -bq / q
        else:
            return Fr(0)
    return r


def run(delta, X=3000):
    kk = [None] + [k_fn(m, delta) for m in range(1, X + 1)]
    bb = [None] + [binf(e, delta) for e in range(1, X + 1)]
    # explicit values claimed in the proof of (i)
    for q in primes_upto(200):
        if (2 * delta) % q:
            assert kk[q] == Fr(4, q * (q - 4)) and (q * q > X or kk[q * q] == Fr(-1, q * (q - 4)))
        else:
            assert kk[q] == Fr(-1, q) and (q * q > X or kk[q * q] == 0)
    # convolution identity b^inf(e) = sum_{nm=e} k(m)/n
    for ee in range(1, X + 1):
        s = sum(kk[m] / (ee // m) for m in divisors(ee))
        assert s == bb[ee], (ee, s, bb[ee])
    # part (ii): random Psi, o, Z1, Z2 (y > Z2)
    for trial in range(40):
        o = random.choice([1, 3, 5, 7, 15, 21, 35, 105, 11 * 13, 2, 6, 9, 45])
        Z1 = random.uniform(1, 200)
        Z2 = random.uniform(Z1 + 1, X)
        Psi = {z: Fr(random.randint(-9, 9), random.randint(1, 5)) for z in range(1, X + 1)}
        lhs = sum(bb[z] * Psi[z] for z in range(1, X + 1) if Z1 <= z < Z2 and gcd(z, o) == 1)
        rhs = Fr(0)
        for m in range(1, X + 1):
            if gcd(m, o) != 1 or kk[m] == 0:
                continue
            n = 1
            while n * m < Z2:
                if n * m >= Z1 and gcd(n, o) == 1:
                    rhs += kk[m] * Fr(1, n) * Psi[n * m]
                n += 1
        assert lhs == rhs, (delta, o, lhs, rhs)
    # how many n in the unfolded sum are NOT odd/squarefree/prime to delta: just to document
    # part (i): sum |k(m)| m^{1/3} as Euler product over q<=10^6 vs partial sums
    prod = 1.0
    for q in primes_upto(10 ** 6):
        bq = 0.0 if (2 * delta) % q == 0 else 1.0 / (q - 4)
        prod *= 1 + abs(bq - 1.0 / q) * q ** (1 / 3) + abs(bq / q) * q ** (2 / 3)
    part = sum(abs(float(kk[m])) * m ** (1 / 3) for m in range(1, X + 1))
    # tail check sum_{m>M}|k(m)| <= prod * M^{-1/3}
    worst = 0.0
    tail = sum(abs(float(kk[m])) for m in range(1, X + 1))
    full = 1.0
    for q in primes_upto(10 ** 6):
        bq = 0.0 if (2 * delta) % q == 0 else 1.0 / (q - 4)
        full *= 1 + abs(bq - 1.0 / q) + abs(bq / q)
    run_ = 0.0
    for M in range(1, X):
        run_ += abs(float(kk[M]))
        t = full - run_  # sum_{m>M}|k(m)|
        worst = max(worst, t * M ** (1 / 3) / prod)
    print(f"delta={delta:4d}: conv OK, (ii) OK; sum|k|m^(1/3): product={prod:.4f}, partial(m<={X})={part:.4f};"
          f" sum|k|={full:.4f}; max_M tail*M^(1/3)/c_delta={worst:.3f}")


for d in [1, 2, 3, 5, 15, 105, 1155]:
    run(d)
print("k lemma OK")
