import math
from primelab import linear2 as L

def test_singular():
    assert abs(L.singular(1, 1, 4) - 2 * L.C2) < 1e-15
    assert abs(L.singular(3, 1, 4) - 4 * L.C2) < 1e-15        # coefficient 3 acts as a divisor
    assert L.singular(3, 1, 6) == 0.0 and L.singular(1, 1, 7) == 0.0 and L.singular(1, 2, 8) == 0.0
    assert abs(L.singular(1, 2, 15) - 2 * L.C2 * 2 * 4 / 3) < 1e-14

def test_R_against_brute_force():
    L.build(10000)
    for a, b in [(1, 1), (1, 2), (3, 1)]:
        for s in (1, -1):
            for N in (97, 98, 1000, 1001, 2310, 2311):
                assert abs(L.R((a, b, s, N))[4] - L.ref(a, b, s, N)) < 1e-9 * max(1.0, L.ref(a, b, s, N))

def test_D_against_exact_sum():
    N = 20000
    exact = sum(math.log(N - n) * math.log(n) for n in range(1, N))   # (1,1,+): all lattice points
    assert abs(L.D(1, 1, 1, N) - exact) / exact < 2e-3
