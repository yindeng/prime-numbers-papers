import mpmath as mp
from primelab import zmeasure as Z


def test_d2_closed_form():
    # d_2: Vstar = (1 - 2 theta)^3 (exp126)
    for th in (0.1, 0.25, 0.4):
        assert abs(Z.Vstar(2, 2, th) - (1 - 2 * th) ** 3) < 1e-12


def test_identity_with_olshanski():
    # exp129: Vstar = 1 - (1 - F) for theta <= 1/2, real and complex dials
    for z in (0.75, 0.5 + 0.5j):
        zp = complex(z).conjugate()
        for th in (0.2, 0.4):
            assert abs(Z.Vstar(z, zp, th) - (1 - Z.one_minus_F(z, zp, th, M=40))) < 1e-10


def test_exp129_recorded_values():
    # p2_129_out.txt
    assert abs(Z.Vstar(1j, -1j, 0.3).real - 0.83793382) < 1e-8
    assert abs(Z.Vstar(0.5 + 0.5j, 0.5 - 0.5j, 0.5).real - 0.078933664) < 1e-9


def test_rho_series_and_conv_exp138():
    # rho series reproduces Vstar; exp138 theory138.json recorded values
    cz = Z.rho_coeffs(0.5, 0.5)
    assert abs((1 - Z.rho(cz, 0.3)) - Z.Vstar(0.5, 0.5, 0.3)) < 1e-15
    r = Z.laws(0.5, 0.5, 0.3)
    assert abs(r['conv'] - 0.2605) < 1e-4 and abs(r['maxlaw'] - 0.2190) < 1e-4
    r = Z.laws(0.5 + 0.5j, 0.5 - 0.5j, 0.2)
    assert abs(r['conv'] - 0.6400) < 1e-4
