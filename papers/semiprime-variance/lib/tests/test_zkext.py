"""zkext (C, moved from exp229 ext229t.c): exp 229's recorded line sums and densities (predA.json, cells h9 th0.2/0.3),
the k = 1 case against the plain Hardy–Littlewood sum, and Parseval-type sanity of the densities."""
import pytest
from primelab.zkext import line_sums

L9 = 20.818576016751


@pytest.mark.parametrize('Y,S5,S10', [
    (63, [0.0105327231984, 0.0358523737362, 0.0271476526815, 0.0216175084467],
         [0.0104725596063, 0.035863066309, 0.026762956402, 0.0212716707665]),
    (501, [0.0153505123331, 0.0432459414616, 0.0393225719467, 0.0342532292383],
          [0.0152995390089, 0.0431653482064, 0.038956073817, 0.0338167196451])])
def test_exp229_recorded(Y, S5, S10):
    m, S = line_sums(L9, Y, 10 * Y)
    for a, b in zip(m, [0.048027888731, 0.154991321759, 0.226420975692, 0.213313922381]):
        assert abs(a - b) < 1e-11
    for Q, rec in ((5 * Y, S5), (10 * Y, S10)):
        for a, b in zip(S[Q], rec):
            assert abs(a - b) < 1e-10 * (1 + abs(b))


def test_k1_is_hardy_littlewood():
    # without beta, [z^1] A_q = mu(q)/phi(q) * m_1 for squarefree q (and 0 otherwise) as long as no cofactor is pruned
    import math
    m, S = line_sums(L9, 7, 60, beta=False)
    def phi(q):
        r, n, p = q, q, 2
        while p * p <= n:
            if n % p == 0:
                while n % p == 0: n //= p
                r -= r // p
            p += 1
        return r - r // n if n > 1 else r
    def sqfree(q):
        return all(q % (p * p) for p in range(2, int(math.isqrt(q)) + 1))
    def W(q, Y=7):
        from itertools import product
        # W_Y(q) = phi(q) - sum over a coprime to q of |sum_{0<=h<Y} e(ah/q)|^2 / Y  (oneswap.c's definition)
        import cmath
        tot = 0
        for a in range(1, q + 1):
            if math.gcd(a, q) == 1:
                tot += abs(sum(cmath.exp(2j * math.pi * a * h / q) for h in range(Y))) ** 2 / Y
        return phi(q) - tot
    ref = sum((m[0] / phi(q)) ** 2 * W(q) for q in range(2, 61) if sqfree(q))
    assert abs(S[60][0] - ref) < 1e-7 * ref   # agrees to ~1e-8 (lambda Taylor coefficients by DFT)
