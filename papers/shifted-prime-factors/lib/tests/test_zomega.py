import numpy as np
from primelab import zomega as Z

C2 = 0.6601618158468696


def test_closed_form_and_trivial_dial():
    for p in (3, 5, 7, 101):
        for z, w in [(0.3 + 0.2j, 1.7), (-1, -1), (1j, 0.5)]:
            assert abs(Z.local_ratio(p, z, w, 1) - (1 - (z - 1) * (w - 1) / (p - 1) ** 2)) < 1e-12
    for h in (1, 2, 6, 30):
        assert abs(Z.singular(0.7 + 0.3j, 1, h) - 1) < 1e-12


def test_hardy_littlewood_corner():
    # exp124: S_{0,0}(h) = Hardy-Littlewood constant for even h, 0 for odd h
    assert abs(Z.singular(0, 0, 1)) < 1e-12
    for h, f in [(2, 1), (6, 2), (30, 2 * 4 / 3)]:
        assert abs(Z.singular(0, 0, h).real - 2 * C2 * f) < 1e-7


def test_exp124_recorded_values():
    # exp124 sing124.py output and ctab124.txt (size-shift c, P = 1e5)
    assert abs(Z.singular(0.5, 0.5, 1).real - 0.68138) < 1e-5
    assert abs(Z.singular(0.25, 0.25, 30).real - 2.17356) < 1e-5
    assert abs(Z.c_corr(0.5, 0.5, 1, P=10 ** 5).real - 0.370) < 1e-3
    assert abs(Z.c_corr(0.5, 1.5, 30, P=10 ** 5).real - 0.654) < 1e-3
    L = np.log(1e12)
    assert abs(Z.corrected(0.5, 0.5, 1, L) - Z.singular(0.5, 0.5, 1) * (1 + Z.c_corr(0.5, 0.5, 1, P=10 ** 5) / L)) < 1e-6


def test_c_corr_no_branch_cut():
    # r_2 = -1 at (i, -i, h = 1); c = -sum log p (z-1)(w-1)(z+w)/((p-1)^2 r_p) = 0 since z + w = 0
    assert abs(Z.c_corr(1j, -1j, 1, P=10 ** 4)) < 1e-6
    # agrees with corrected() (which never took logs) at a complex point
    L = 30.0
    z, w, h = 0.6 + 0.7j, 0.9 - 0.4j, 6
    lhs = Z.corrected(z, w, h, L)
    rhs = Z.singular(z, w, h) * (1 + Z.c_corr(z, w, h, P=10 ** 5) / L)
    assert abs(lhs - rhs) < 1e-6
