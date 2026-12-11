"""Tests for twistl and ecap (moved from exp 718)."""
import os, subprocess, math
from primelab import twistl as T
HERE = os.path.dirname(os.path.abspath(__file__)); BIN = os.path.join(HERE, '..', 'primelab', 'ecap')

def test_ecap_and_central_value(tmp_path):
    out = subprocess.run([BIN, '1', '0', '0', '-8', '0', '12000'], capture_output=True, text=True, check=True).stdout
    P = {int(a): int(b) for a, b in (l.split() for l in out.splitlines())}
    assert [P[p] for p in (2, 3, 5, 7, 11, 13)] == [1, 1, 0, -4, 0, -4]      # 114.2.a.c (exp 716)
    an = T.an_from_ap(P, {2, 3, 19})
    assert an[4] == 1 and an[35] == 0 and an[49] == 16 - 7
    r23 = T.central_twist(an, 114, 23); r119 = T.central_twist(an, 114, 119)
    assert abs(r23 - 27.7735256008) < 1e-6          # exp 718's Omega for l = 19
    assert abs(r119 / r23 - 4) < 1e-6                # b = 2
    assert T.central_twist(an, 114, 10007) is None

def test_jacobi_sqfree():
    assert [T.jacobi(a, 15) for a in range(1, 8)] == [1, 1, 0, 1, 0, 0, -1]
    assert T.sqfree(23) and not T.sqfree(575)
