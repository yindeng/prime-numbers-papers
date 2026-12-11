"""oneswap (C, moved from exp133 q133.c) and sdelange (moved from exp133 sd133.py): exp 133's recorded values,
a brute-force reference value, and the Selberg–Delange mean density against the integer mean at 1e9."""
import pytest
from primelab.oneswap import line_sum
from primelab.sdelange import lambdas, density

# exp 133 lambda133.json
LAM = {0.5: [0.5143101782671473, 0.12361676791372563, 0.07675166519451329, -0.13657619928168327],
       1j: [0.1028491773379506 + 1.5518325816873815j, 3.0396948513878552 - 1.6103671143910627j,
            -2.2742439728328083 - 12.16358470313231j, -55.95193432762823 - 30.855298220767935j],
       0.5 + 0.5j: [0.5627243514667288 + 0.49273421696123265j, 0.1332087178353628 - 0.21410559744452717j,
                    -0.3073885431587068 - 0.17272679667438282j, -1.6863768027258939 + 0.5259488038686863j]}


@pytest.mark.parametrize('z,beta,rec', [
    (0.5, False, [0.7658809526, 0.766780635666, 0.767137711962]),
    (0.5, True, [0.758587462755, 0.759489918577, 0.759847897356]),
    (1j, False, [20.1039255895, 20.0004618757, 20.0617708944]),
    (1j, True, [19.5483324742, 19.4499592969, 19.5017809104])])
def test_exp133_recorded(z, beta, rec):
    # exp 133 S133_cache.json, cell 1e9 (L = log(1e9 + 4e6)), Y = 63, checkpoints 10Y, 20Y, 40Y
    S = line_sum(z, LAM[z], 20.727257858216, 63, 40 * 63, beta)
    for Q, r in zip((630, 1260, 2520), rec):
        assert abs(S[Q] - r) < 1e-9 * (1 + abs(r))


def test_bruteforce_reference():
    # exp 133: full enumeration of valuations and W_Y from its definition (sum over a), z = i, L = 20.7, Y = 7, Q = 60
    assert abs(line_sum(1j, LAM[1j], 20.7, 7, 60)[60] - 5.770041323850846) < 1e-9


def test_density_matches_integers():
    # mean of 0.5^Omega(n) on [1e9, 1e9 + 8e6) is 0.111482 (exp 130 totals); 4-term density 0.111489
    assert abs(float(density(LAM[0.5], 0.5, 1e9 + 4e6)) - 0.111489) < 2e-6


def test_lambdas_recorded():
    lam = lambdas(0.5)
    for a, b in zip(lam, LAM[0.5]):
        assert abs(complex(a) - b) < 1e-12
