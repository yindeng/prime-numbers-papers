"""Tests for spthecke and newspace6l (moved from exp 716)."""
import numpy as np
from primelab import spthecke as S, newspace6l as NS

def test_charpoly_small():
    M = np.array([[2, 1], [0, 3]]); assert S.charpoly(M, 7) == [1, 2, 6]       # x^2 - 5x + 6 mod 7
    M = np.array([[0, 1, 0], [0, 0, 1], [5, 3, 2]]); assert S.charpoly(M, 11) == [1, (-2) % 11, (-3) % 11, (-5) % 11]

def test_rank_and_solve():
    A = np.array([[1, 2, 3, 4], [2, 4, 6, 8], [0, 1, 1, 0]]); idx, piv = S.rref_rows(A, 13); assert idx == [0, 2]
    X = np.array([[1, 2], [3, 5]]); Y = np.array([[4, 1], [0, 2]]); Z = S.solve_mod(X, Y, 17)
    assert ((X @ Z - Y) % 17 == 0).all()

def test_T_matches_definition():
    l, q = 31, 5; rng = np.random.default_rng(1); v = rng.integers(0, l, 4000).astype(np.int64)
    out = S.T(v, q, l)
    for n in range(1, len(out)):
        N = 24 * n - 1; val = S.chi12(q) * int(S.legv(-N, q)) * v[n]
        if (q * q * N) % 24 == 23: val += v[(q * q * N + 1) // 24]
        if N % (q * q) == 0: val += q * v[(N // (q * q) + 1) // 24]
        assert out[n] == val % l

def test_newspace_charpoly_orbit():
    f = {'dim': 1, 'traces': [1, 1, 1, 0, 2, 0, -4] + [0] * 993}
    assert NS.charpoly_orbit(f, 5, 29) == [1, 2]          # root chi12(5) * 2 = -2
    assert NS.charpoly_orbit(f, 7, 29) == [1, (-4) % 29]  # chi12(7) = -1, a_7 = -4: root 4
    g = {'dim': 2, 'traces': [2] + [0] * 3 + [2] + [0] * 19 + [-6] + [0] * 975}
    P = NS.charpoly_orbit(g, 5, 101)
    # tr a_5 = 2, tr a_25 = -6 -> tr a_5^2 = -6 + 2*5 = 4 -> e2 = (4 - 4)/2 = 0: roots of x^2 - 2x (times chi12(5) = -1): x^2 + 2x
    assert P == [1, 2, 0]
