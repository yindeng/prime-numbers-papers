import os, subprocess
import sympy

BIN = os.path.join(os.path.dirname(__file__), '..', 'primelab', 'omegawin')


def omega_range(x0, n):
    out = subprocess.run([BIN, str(x0), str(n)], capture_output=True, text=True, check=True).stdout.split()
    return [int(v) for v in out]


def test_small_range_including_0_and_1():
    got = omega_range(0, 3000)
    assert got[0] == 0 and got[1] == 0
    for n in range(2, 3000):
        assert got[n] == sum(sympy.factorint(n).values()), n


def test_windows_at_1e12_and_1e15():
    for x0 in (10 ** 12 - 500, 10 ** 15 + 7):
        got = omega_range(x0, 1500)
        for i in range(0, 1500, 7):
            assert got[i] == sum(sympy.factorint(x0 + i).values()), x0 + i


def test_exp293_moments():
    # exp293 dev293_1e8.txt checkpoint N = 1e6: mean Omega over 2 <= n <= 1e6 = 3.626623
    got = omega_range(2, 10 ** 6 - 1)
    assert abs(sum(got) / len(got) - 3.626623) < 1e-6
