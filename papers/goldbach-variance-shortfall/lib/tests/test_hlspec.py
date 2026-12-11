"""Tests for primelab.hlspec (exp 221's HL pair covariance and spectral variance formula, moved by exp 222)."""
import math
import numpy as np
from primelab.hlspec import pair_tables, spectrum, bin_var, iid_var, c0, Mz, smooth_periodogram

def test_pair_tables_recorded_values():
    c, S2 = pair_tables(50000, 13)
    assert abs(Mz(13) - 5.213541666666666) < 1e-12
    assert abs(c[1] + 0.04758516) < 1e-7 and abs(c[3] + 0.09517032) < 1e-7      # exp 221's exploration printout
    assert abs(c[1:50001].sum() + 8.790161614) < 1e-6
    assert (S2[1:] - c[1:] > 0).all()                 # S2 - c = 4 S2small (the l <= z part) > 0

def test_bin_var_white_spectrum_is_iid():
    L, Xs = 1 << 12, 1000
    S = spectrum(np.zeros(11), 3.0, Xs, L)            # white: c(k) = 0 for k >= 1
    a = np.zeros(L); a[5:20] = 1.0
    v = bin_var(S, a, Xs)
    assert abs(v - Xs * 9.0 * 15) < 1e-6 * v
    assert abs(iid_var(S, a, Xs) - v) < 1e-6 * v

def test_smooth_periodogram_white_noise_mean():
    x = np.random.default_rng(1).standard_normal(4096) * 2.0
    S = smooth_periodogram(x, 8192)
    assert abs(S[1:].mean() - 4.0) < 0.3
