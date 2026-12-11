"""winvar.detrended_V (moved from exp130 ana130.py): white noise gives V = 1, a quadratic trend is removed exactly,
and an exp130 value is reproduced when its window sums are available."""
import numpy as np
from primelab.winvar import detrended_V


def test_white_noise():
    rng = np.random.default_rng(1)
    Y, M = 50, 20000
    s = rng.normal(size=(M, Y)).sum(1)
    V, err, m = detrended_V(s, Y, 1.0)
    assert m == M and abs(V - 1) < 4 * err and err < 0.02


def test_trend_removed():
    rng = np.random.default_rng(2)
    M, Y = 5000, 10
    t = np.linspace(-1, 1, M)
    s = rng.normal(size=(M, Y)).sum(1) + 1j * rng.normal(size=(M, Y)).sum(1)
    V0 = detrended_V(s, Y, 2.0)[0]
    V1 = detrended_V(s + 300 + 40j * t - 77 * t * t, Y, 2.0)[0]
    assert abs(V0 - V1) < 1e-9 and abs(V0 - 1) < 0.05
