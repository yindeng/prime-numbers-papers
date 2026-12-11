"""Tests for primelab.gapmodel (exp 499's model499.py, moved by exp 504; P_full and gap_moment new in exp 504)."""
import math
from primelab import gapmodel as gm


def test_reproduces_exp499_order4():
    t = gm.tables(780)                                       # exp 499 model499_exp36L_out.txt, L = 19.10, R = 4
    cV, kap, _ = gm.moments(19.10, 4, 6, t, 40)
    assert abs(cV - (-1.94290)) < 2e-5 and abs(kap[0] - 0.51606) < 2e-5 and abs(kap[1] - 0.42075) < 2e-5


def test_gap_moment_consistent_with_cV():
    L = 10.0; t = gm.tables(420)
    cV, _, _ = gm.moments(L, 3, 2, t, 40)
    P = gm.P_full(L, 3, 2, t, 40)
    assert abs(gm.gap_moment(1, L, P[0]) - 1) < 1e-12
    u = 1/L; v = 1 - u*math.log(L) + cV*u                    # u^2 Var g
    assert abs(gm.gap_moment(2, L, P[0]) - (1 + v)/2) < 1e-12
