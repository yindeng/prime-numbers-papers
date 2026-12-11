"""lpflaw (moved from exp236 ana236.py; K_shift, table new in exp237)."""
import math
from primelab.lpflaw import dickman, K_shift, GAMMA


def test_dickman():
    assert abs(dickman(1.5) - (1 - math.log(1.5))) < 1e-6
    assert abs(dickman(2.0) - (1 - math.log(2))) < 1e-6
    assert abs(dickman(3.0) - 0.0486083882911) < 1e-6        # rho(3)


def test_K_shift():
    A345308 = 1.2269688056                                      # sum_l log l/(l-1)^2
    assert abs(K_shift(1) - (GAMMA - A345308)) < 1e-6
    assert abs(K_shift(-1) - K_shift(1)) < 1e-12
    assert abs(K_shift(2) - 0.736541) < 1e-5                    # exp 236
    assert abs(K_shift(4) - K_shift(2)) < 1e-12
    for a in (2, 6, 30, 210):                                   # compact form gamma - A345308 + sum_{l|a} l log l/(l-1)^2
        ls = [l for l in (2, 3, 5, 7) if a % l == 0]
        assert abs(K_shift(a) - (GAMMA - A345308 + sum(l * math.log(l) / (l - 1) ** 2 for l in ls))) < 1e-6


def test_K_shift_cache_independent_of_call_order():
    """review: a small-P call first must not change the default result."""
    k0 = K_shift(1)
    K_shift(1, P=10)
    assert K_shift(1) == k0
