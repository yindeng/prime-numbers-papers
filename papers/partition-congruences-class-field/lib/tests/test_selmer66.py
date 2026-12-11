"""selmer66 (moved from exp724 sel724.py): 2-isogeny Selmer bound of twists of 66a."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from primelab.selmer66 import sbound


def test_known_values():
    # exp 722: L(66a x chi_{-N}, 1) = 0 for N = 287, 815, 1247 (s must be >= 2); nonzero at 23, 47, 71, 119
    for N in (287, 815, 1247):
        assert sbound(-N) == 2
    for N in (23, 47, 71, 119, 191):
        assert sbound(-N) == 0
    assert sbound(-17495) == 2          # large prime factor 3499: the exact mod-p rule


def test_parity():
    # root number +1 for every squarefree N = 23 mod 24 with (-N|11) = -1, so s is even
    from sympy import factorint
    for N in range(23, 6000, 24):
        if N % 11 == 0 or pow(-N % 11, 5, 11) != 10: continue
        f = factorint(N)
        if max(f.values()) > 1: continue
        assert sbound(-N, list(f)) % 2 == 0, N
