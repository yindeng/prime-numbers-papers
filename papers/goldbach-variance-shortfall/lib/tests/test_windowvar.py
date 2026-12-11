"""Tests for primelab.windowvar (exp 225's window-variance closed form, moved and generalised by exp 226)."""
import math, os
import numpy as np
import pytest
from primelab.windowvar import vhl_closed, exact_hl_piece, steady, E_zeros
from primelab.sieve import mangoldt_upto

def test_vhl_closed_total_window():
    assert abs(vhl_closed(0.5, 1.0) - (math.log(2 / math.pi) - 0.5772156649015329)) < 1e-12   # exp 225's -1.0288

def test_closed_form_matches_exact_hl_sum():
    N1, N2 = 400000, 440000
    for a, b in ((0.5, 1.0), (0.5, 0.7)):
        ex, sb = exact_hl_piece(N1, N2, a, b, S=20)
        cl, _ = steady(N1, N2, a, b, e=0.0, Sbar=sb)
        assert abs(sb - 4.0) < 1e-3
        assert abs(ex - cl) < 0.02 * abs(cl) + 5e-4

ZF = os.path.join(os.path.dirname(__file__), '../../code/exp193_zeros_dial/zeros193.npy')
@pytest.mark.skipif(not os.path.exists(ZF), reason='zero list not present')
def test_zeros_reproduce_window_error_and_exp225():
    gam = np.load(ZF); lam = mangoldt_upto(1_100_000); cps = np.concatenate([[0.0], np.cumsum(lam)])
    psi = lambda x: cps[int(math.floor(x)) + 1]
    N = 1000000; Ep = psi(N) - psi(N / 2) - N / 2
    assert abs(E_zeros(N, 0.5, 1.0, gam) - Ep) < 0.05 * math.sqrt(N)
    fs, e = steady(500000, 550000, 0.5, 1.0, gam=gam)
    assert abs(fs + 0.0155) < 0.0003 and abs(e - 0.115) < 0.002            # exp 225's compare225 row

def test_wide_window_does_not_overflow():
    ex, sb = exact_hl_piece(1000, 1100, 0.1, 0.9, S=2)          # review: windows wider than N/2
    assert np.isfinite(ex)
