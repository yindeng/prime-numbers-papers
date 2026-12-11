"""zmeas.c (moved from exp129 zmeas129.c): z-measure law of lambda_1 by exact enumeration."""
import os, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'zmeas')
EXP = os.path.join(HERE, '..', '..', 'code')


def run(zr, zi, n):
    out = subprocess.run([BIN, str(zr), str(zi), str(n)], capture_output=True, text=True, check=True).stdout.split('\n')
    P = np.array([float(l.split()[1]) for l in out if l and not l.startswith('total')])
    tot = float([l for l in out if l.startswith('total')][0].split()[1])
    return P, tot


def test_total_mass_and_integer_z():
    P, tot = run(0.5, 0.3, 30)
    assert abs(tot - 1) < 1e-12
    P, tot = run(2, 0, 20)                  # z = 2: no mass on lambda_1 < n/2
    assert abs(tot - 1) < 1e-12 and P[:9].sum() == 0


def test_matches_exp126_and_exp129_outputs():
    for (zr, zi), f in [((0.5, 0), 'exp126_zmeasure/lam/lam_z0.5_n40.txt'), ((0.5, 0.5), 'exp129_one_swap_identity/lam/lam_0.5_0.5_n40.txt')]:
        P, _ = run(zr, zi, 40)
        ref = np.array([float(l.split()[1]) for l in open(os.path.join(EXP, f)) if not l.startswith('total')])
        assert np.max(np.abs(P - ref)) < 1e-14


def run_fm(zr, zi, n):
    out = subprocess.run([BIN, str(zr), str(zi), str(n), 'fm'], capture_output=True, text=True, check=True).stdout.split('\n')
    P = np.array([float(l.split()[1]) for l in out if l and not l.startswith('total') and not l.startswith('fm')])
    E = np.array([[float(v) for v in l.split()[2:]] for l in out if l.startswith('fm')])   # E[m] = (E1, E2, E3) at m = 0..n
    return P, E


def test_fm_option_exp202():
    """E_r = E[binom(N_m, r)], N_m = #rows > m.  Inclusion-exclusion (Gorodetsky-Rodgers A.5) with N_m <= 3 for m >= n/4:
    P(lambda_1 <= m) = 1 - E1 + E2 - E3; the law of lambda_1 is unchanged by the option; z = 2 has at most two rows."""
    n = 30
    P0, _ = run(0.5, 0.3, n)
    P, E = run_fm(0.5, 0.3, n)
    assert np.max(np.abs(P - P0)) == 0
    cdf = np.concatenate([[0.0], np.cumsum(P)])                       # cdf[m] = P(lambda_1 <= m)
    for m in range(n // 4 + 1, n + 1):
        assert abs(cdf[m] - (1 - E[m, 0] + E[m, 1] - E[m, 2])) < 1e-12
    assert abs(E[0, 0] - 1) > 0.5                                        # E[#rows] at m = 0 is not 1
    P2, E2 = run_fm(2, 0, 20)
    assert np.max(np.abs(E2[:, 2])) < 1e-12 and np.all(E2[:, 1] >= -1e-12) and np.all(E2[:, 1] <= 1 + 1e-12)
