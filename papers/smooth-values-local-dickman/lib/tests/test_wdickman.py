"""Tests for wdickman (moved from exp 743's wd743.c; poly 2 added for exp 744)."""
import os, subprocess
P = os.path.join(os.path.dirname(__file__), '..', 'primelab')
def run(*args):
    out = subprocess.run([os.path.join(P, 'wdickman')] + [str(a) for a in args], capture_output=True, text=True, check=True).stdout
    return [float(l.split()[3]) for l in out.split('\n') if l.strip()]
def test_exp743_value():
    # exp 743's registered model value for n^2+1, n in [1e9, 1.1e9], a = 0.4 (model743.txt)
    assert abs(run(1, 1e9, 1.1e9, 20, 0.001, 10000, 0.4)[0] / 1.5501871e-04 - 1) < 1e-6
def test_integers_near_rho():
    # poly 0: integers of size n^2 with n = 1e4, a = 1 (u = 2): close to rho(2) = 0.3069 (finite-size value lower)
    v = run(0, 1e4, 1e4 + 1, 1, 0.001, 1000, 1.0)[0]
    assert 0.25 < v < 0.31
def test_shifted_primes_normalised():
    # poly 2: at a just below 1 essentially every p - 1 is smooth, so the model gives 1
    assert abs(run(2, 1e8, 1.1e8, 10, 0.001, 10000, 0.999)[0] - 1) < 1e-3
def test_cubics_pinned():
    # polys 4 (n^3+2) and 5 (n^3-3n+1), added for exp 745; values pinned when added (exp 745's exploration at
    # n ~ 1e6 matched the sieve within 1.6 sigma in all 12 cells)
    v4, = run(4, 1e5, 1.1e5, 2, 0.001, 1000, 0.8); v5, = run(5, 1e5, 1.1e5, 2, 0.001, 1000, 0.8)
    assert abs(v4 / 4.7728844e-03 - 1) < 1e-6 and abs(v5 / 3.9811967e-03 - 1) < 1e-6
def test_cubics_ramified_in_recursion():
    # with P0 = 2 the ramified prime 3 goes through the log-derivative recursion (review): finite and close
    # to the exact-convolution value
    for poly, ref in ((4, 4.7728844e-03), (5, 3.9811967e-03)):
        v, = run(poly, 1e5, 1.1e5, 2, 0.001, 2, 0.8)
        assert abs(v / ref - 1) < 1e-3
