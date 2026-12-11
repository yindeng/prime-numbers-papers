"""Tests for primelab.bprofile (exp 211's one-dimensional reduction of B, moved by exp 212)."""
import numpy as np
from primelab import bprofile as P

def test_reproduces_exp211_value():
    # exp 211, asym211_ex1_out.txt: N = 1e5 (band [1e5, 2e5)), z = 13, TOTAL num / N^2 = +1.118424
    N1, N2, z = 10 ** 5, 2 * 10 ** 5, 13
    ph, _ = P.Phi(N2 // 2, z); ps, _ = P.Phi(N2 // 2, z, 'e')
    num = (ph * P.Omega(N1, N2, 'TOTAL')).sum() + (ps * P.Lam(N1, N2, 'TOTAL')).sum()
    assert abs(num / N1 ** 2 - 1.118424) < 5e-6

def test_profile_terms_matches_Phi():
    # with no small primes (z = 2) the e-profile of Phi is the four-slot and two three-slot terms (the P2 term is 0)
    T = 20000
    ref, _ = P.Phi(T, 2, 'e')
    new = P.profile_terms(T, [(-1, 'e4'), (+1, 'e3'), (+1, 'e3')], P.local)
    assert np.allclose(new, ref, rtol=1e-11, atol=1e-13)
