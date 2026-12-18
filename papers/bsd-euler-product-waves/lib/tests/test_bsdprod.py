"""bsdprod (model, smooth moved from exp776 ana776.py): smoothing of a sine equals the analytic Gaussian damping;
scaled_error recovers a planted D."""
import math
import numpy as np
from primelab import bsdprod as B


def test_smooth_matches_model_damping():
    h, sig = 0.005, 0.05
    t = np.arange(5.0, 15.0, h); g = np.array([7.3, 21.0])
    raw, _ = B.model(g, t)
    sm, k = B.smooth(raw, sig, h)
    exact, _ = B.model(g, t, sig)
    assert np.abs(sm[k:-k] - exact[k:-k]).max() < 1e-3


def test_model_values():
    t = np.array([2.0]); g = np.array([1.0])
    f1, f2 = B.model(g, t)
    assert abs(f1[0] - 2 * math.sin(2.0)) < 1e-12 and abs(f2[0] - (2 * math.sin(2.0) - math.cos(2.0))) < 1e-12


def test_scaled_error_planted():
    x = np.exp(np.linspace(7, 12, 50)); t = np.log(x)
    r, Lr = 1, "0.3059997738340523018204836833"
    logC = 0.5 * math.log(2) + r * 0.5772156649015329 + math.log(1) - math.log(float(Lr))
    D0 = np.sin(t)
    L = D0 / t + r * np.log(t) + logC - math.log(1.5)       # one local factor 1.5 at p = 2 is added back
    t2, D = B.scaled_error(x, L, r, Lr, [(2, 1.5)])
    assert np.abs(D - D0).max() < 1e-9
