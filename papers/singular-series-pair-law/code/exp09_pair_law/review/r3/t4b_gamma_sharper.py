# Optional remark: the term Q1/(pi^2 H j^2) in Gamma_j can be replaced by mu_j/2
# (since sin^2(theta) <= min(1, theta^2)), giving sum_{0<|j|<=J} Gamma_j <= 9 + 2 ln J without the Q1/H term.
import random
import numpy as np
from math import pi
random.seed(8)
worst = 0.0
for trial in range(4000):
    H = 10 ** random.uniform(0.5, 6)
    Q1 = H * 10 ** random.uniform(-3, 4)
    j = random.choice([1, -1, 2, 3, 5, 10, 37, 100, 1000])
    delta = random.choice([1, 2, 3, 15, 105])
    if Q1 < 2 * pi * abs(j) * delta:
        continue
    N1 = 10 ** random.uniform(0, 4)
    qt = Q1 / N1
    sigma = random.choice([-1, 0, 1])
    npts = int(min(4e6, max(20000, 400 * H * abs(j) / Q1)))
    n = np.linspace(N1, 2 * N1, npts)
    Q = qt * n
    th = pi * H * j / Q
    g = (H / Q) * (np.sin(th) / th) ** 2
    vp = g / n * np.exp(2j * pi * sigma * j * delta / Q)
    tot = np.abs(vp).max() + np.abs(np.diff(vp)).sum()
    mu = min(H / Q1, 2 * Q1 / (pi ** 2 * H * j * j))
    worst = max(worst, tot * N1 / (3.5 * mu + 1 / abs(j)))
print(f"max (sup+Var) N1 / (3.5 mu_j + 1/|j|) = {worst:.4f}")
assert worst <= 1
