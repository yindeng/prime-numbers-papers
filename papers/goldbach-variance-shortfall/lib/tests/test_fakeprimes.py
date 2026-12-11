"""Tests for primelab.fakeprimes (moved from exp192 fake192.py), as in exp 192's check192.py: the truncated Euler products equal
direct period averages, and for fakes the label-split model equals the full-period average of the exact conditional expectation
with the fixed slots frozen."""
import numpy as np
from primelab.shifted import Lmax
from primelab.labelsplit import labels190, split
from primelab.fakeprimes import FakeSetup, cond

def test_euler_products_vs_period_averages():
    st = FakeSetup(3000, 7, 0); n = np.arange(210, 420); mu = st.mu
    for g in range(1, 40):
        assert abs(np.mean(mu[n] * mu[n + g]) - st.Sg[g]) < 1e-12
        assert abs(np.mean(mu[n] * st.Sg[n + g]) - st.X[g]) < 1e-12
        assert abs(np.mean(st.Sg[n] * st.Sg[n + g]) - st.G(g)) < 1e-12

def test_model_is_period_average_of_cond():
    st = FakeSetup(3000, 7, 1)
    for n0, step, nl, kind in ((2007, 0, 2, 'sum'), (2010, 6, 2, 'sum'), (2010, 30, 3, 'diff')):
        lab = labels190(step, nl, n0 // 2 + 2)
        _, _, Wm, Btm, dg = split(st, lab, step, nl, kind, n0)
        L = Lmax(n0, 1.0, kind); na = np.bincount(lab[1:L + 1], minlength=nl).astype(float)
        k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]; lp = lab[P]; cp = step * lp
        mp = (n0 + cp - P) if kind == 'sum' else (n0 + cp + P)
        W = Bt = 0.0
        for j in range(210):
            m = mp + j
            Ec = np.array([(w[lp == a] * st.mu[m[lp == a]]).sum() - na[a] * st.Sg[n0 + j + step * a] for a in range(nl)])
            uq, inv = np.unique(m, return_inverse=True); Bs = np.zeros((nl, len(uq)))
            for a in range(nl): np.add.at(Bs[a], inv[lp == a], w[lp == a])
            vf = np.where(st.mu[uq] > 0, st.cz * (np.maximum(np.log(uq - j), st.cz) - st.cz), 0.0)
            V = (Bs * vf) @ Bs.T
            W += (Ec**2).sum() + np.trace(V); Bt += Ec.sum()**2 - (Ec**2).sum() + V.sum() - np.trace(V)
        assert abs((Wm - W / 210) / dg) < 1e-12 and abs((Btm - Bt / 210) / dg) < 1e-12

def test_cond_at_shifted_frozen_is_consistent():
    st = FakeSetup(3000, 7, 2); lab = labels190(0, 2, 1200)
    Wc, Btc = cond(st, lab, 0, 2, 'sum', 2010)
    assert np.isfinite(Wc) and np.isfinite(Btc) and Wc > 0
