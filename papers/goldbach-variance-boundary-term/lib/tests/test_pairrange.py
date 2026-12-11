import numpy as np
from primelab.shifted import Setup, window
from primelab.pairrange import pair_range

def test_matches_shifted_window_difference_half():
    st = Setup(30000)
    for n in (20001, 20002, 23457):
        a = pair_range(st, n, 0.0, 0.5); b = window(st, 1.0, 'diff', n, 1)
        assert abs(a['model'] - b['model']) < 1e-9 * a['diag']
        assert abs(a['meas'] - b['meas']) < 1e-9 * a['diag'] and abs(a['diag'] - b['diag']) < 1e-9 * a['diag']

def test_far_family_parts_add_up():
    st = Setup(30000); d = pair_range(st, 10001, 1.0, 2.0)
    dg, off, cross, const = d['parts']
    assert d['diag'] == dg and abs(d['model'] - (dg + off - 2 * cross + const)) < 1e-6 * dg and d['meas'] >= 0
