"""Tests for level6k (moved from exp 717)."""
from primelab import level6k as L

def test_cp_weight_dim1():
    f = {'dim': 1, 'traces': [1, -24, 252, -1472, 4830] + [0] * 995}   # Delta: a_5 = 4830
    assert L.cp_weight(f, 5, 101, 12) == [1, (-4830) % 101]

def test_cp_weight_dim2():
    # tr a_5 = 10, tr a_25 = 30, weight 4: sum a_5^2 = tr a_25 + 2 * 5^3 = 280, e2 = (100 - 280) / 2 = -90
    f = {'dim': 2, 'traces': [2, 0, 0, 0, 10] + [0] * 19 + [30] + [0] * 975}
    assert L.cp_weight(f, 5, 1009, 4) == [1, (-10) % 1009, (-90) % 1009]
    assert L.cp_weight(f, 37, 1009, 4) is None            # 37^2 > 1000 stored traces

def test_scale_roots():
    # roots 2, 3 of x^2 - 5x + 6; times 4 -> 8, 12: x^2 - 20x + 96 mod 31
    assert L.scale_roots([1, -5 % 31, 6], 4, 31) == [1, (-20) % 31, 96 % 31]
