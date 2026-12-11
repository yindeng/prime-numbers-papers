# Lemma mi:lem:g: (i) sup and Var of g_j on [Q1,2Q1]; (ii) sum mu_j <= 2 (and the flawed step in its proof);
# (iii) sup+Var of varpi(n) <= Gamma_j/N1 ; (iv) sum over j.
import random
import numpy as np
from math import pi, log

random.seed(4)


def gj_arr(j, Q, H):
    th = pi * H * j / Q
    return (H / Q) * (np.sin(th) / th) ** 2


def mu_j(j, Q1, H):
    return min(H / Q1, 2 * Q1 / (pi ** 2 * H * j * j))


def Gamma(j, Q1, H):
    return 3 * mu_j(j, Q1, H) + Q1 / (pi ** 2 * H * j * j) + 1 / abs(j)


worst_i = worst_iii = 0.0
worst_var_ratio = 0.0
for trial in range(4000):
    H = 10 ** random.uniform(0.5, 6)
    Q1 = H * 10 ** random.uniform(-3, 3)
    j = random.choice([1, -1, 2, 3, 5, 10, 37, 100, 1000])
    delta = random.choice([1, 2, 3, 15, 105])
    if Q1 < 2 * pi * abs(j) * delta:
        continue
    N1 = 10 ** random.uniform(0, 4)
    qt = Q1 / N1
    sigma = random.choice([-1, 0, 1])
    # resolution: oscillation of sin^2(pi H j / Q) over [Q1,2Q1] has ~ H|j|/Q1 periods
    npts = int(min(4e6, max(20000, 400 * H * abs(j) / Q1)))
    n = np.linspace(N1, 2 * N1, npts)
    Q = qt * n
    g = gj_arr(j, Q, H)
    sup_g = g.max()
    var_g = np.abs(np.diff(g)).sum()
    bnd_i = Q1 / (pi ** 2 * H * j * j) + 1 / (2 * abs(j))
    assert sup_g <= mu_j(j, Q1, H) * (1 + 1e-9)
    worst_i = max(worst_i, var_g / bnd_i)
    vp = g / n * np.exp(2j * pi * sigma * j * delta / Q)
    tot = np.abs(vp).max() + np.abs(np.diff(vp)).sum()
    worst_iii = max(worst_iii, tot * N1 / Gamma(j, Q1, H))
print(f"(i)  max Var(g_j)/bound = {worst_i:.4f}   (must be <= 1)")
print(f"(iii) max (sup+Var)(varpi) N1/Gamma_j = {worst_iii:.4f}   (must be <= 1)")
assert worst_i <= 1.0001 and worst_iii <= 1.0001

# (ii): sup over rho = Q1/H of sum_{j != 0} mu_j
worst = 0
for rho in np.exp(np.linspace(log(1e-4), log(1e4), 4001)):
    A, B = 1 / rho, 2 * rho / pi ** 2
    jj = np.arange(1, 2_000_00)
    s = 2 * (np.minimum(A, B / jj ** 2).sum() + B / jj[-1])  # + tail bound
    worst = max(worst, s)
print(f"(ii) sup_rho sum_j mu_j = {worst:.4f}  (claimed <= 2; proof claims < 2*1 via 2*sqrt(2)/pi={2*2**.5/pi:.4f} per sign)")
# the intermediate claim  sum_{j>j0} j^-2 <= 1/j0 for real j0>0 is false, e.g.:
for j0 in (0.9, 1.9, 2.9):
    s = sum(1 / k ** 2 for k in range(int(j0) + 1, 10 ** 6)) + 1e-6
    print(f"     j0={j0}: sum_(j>j0) j^-2 = {s:.4f}  vs 1/j0 = {1/j0:.4f}  -> claim {'holds' if s <= 1/j0 else 'FAILS'}")
# (iv)
w4 = 0
for trial in range(2000):
    H = 10 ** random.uniform(0.5, 6)
    Q1 = H * 10 ** random.uniform(-3, 3)
    J = random.choice([1, 2, 10, 100, 10 ** 4])
    s = sum(Gamma(j, Q1, H) for j in range(1, J + 1)) * 2
    w4 = max(w4, s / (8 + Q1 / H + 2 * log(J)))
print(f"(iv) max sum Gamma_j / (8+Q1/H+2 ln J) = {w4:.4f}")
assert w4 <= 1
