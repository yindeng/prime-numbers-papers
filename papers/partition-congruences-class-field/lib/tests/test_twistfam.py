"""Tests for ecapbsgs and twistfam (moved from exp 728)."""
import os, subprocess, math
from primelab import twistl as T
from primelab import twistfam as F
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(HERE, '..', 'primelab')

def aps(args):
    out = subprocess.run(args, capture_output=True, text=True, check=True).stdout
    return {int(a): int(b) for a, b in (l.split() for l in out.splitlines())}

def test_ecapbsgs_matches_ecap():
    a = aps([os.path.join(P, 'ecapbsgs'), '-7155', '219726', '-1', '1', '30000'])      # 66a short model
    b = aps([os.path.join(P, 'ecap'), '1', '0', '1', '-6', '4', '30000'])               # 66a minimal model
    assert a == b
    c = aps([os.path.join(P, 'ecapbsgs'), '-1296', '11664', '-2', '-3', '200'])        # 37a
    assert [c[p] for p in (2, 3, 5, 7, 11, 13)] == [-2, -3, -2, -1, -5, -2]

def test_cq_ok():
    assert F.cq('37a', 3) == 1 and F.cq('37a', 67) == 4 and F.cq('66a', 5) == 2 and F.cq('66a', 17) == 4
    assert F.ok('37a', 67) and not F.ok('37a', 37) and F.ok('66a', 1511) and not F.ok('66a', 1511 + 24)

def test_central_values():
    an = T.an_from_ap(aps([os.path.join(P, 'ecapbsgs'), '-1296', '11664', '-2', '-3', '40000']), {37})
    x = {N: T.central_twist(an, 37, N) / F.CURVES['37a']['Omega'] for N in (3, 67, 115, 307)}
    assert all(abs(x[N] - v) < 1e-6 for N, v in ((3, 1), (67, 36), (115, 36), (307, 25)))   # exp 728 exploration
