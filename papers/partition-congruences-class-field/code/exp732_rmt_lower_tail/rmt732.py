"""Exp 732: random-matrix (SO(2N)) value distribution rounded to the twist lattice. L = a * det(I - U), U Haar in
SO(2N); x = T * round(sqrt(L / T))^2 (m = 0: vanishing). T as in exp 731 (37a 2^K, 66a 2^(K-1)). For each integer
N = 2..20, a is fitted so the model's mean log2 x (nonzero) at T = 4 equals the observed; N is the one whose T = 4
vanishing share is closest to the observed. The model is then evaluated at every class with >= 150 twists.
usage: python3 rmt732.py CURVE TWISTFAM_OUTPUT"""
import sys
from collections import defaultdict
import numpy as np
from scipy.optimize import brentq
NS = range(2, 21)
def sample(N, n=200000, seed=732):
    rng = np.random.default_rng(seed + N); out = []
    for _ in range(0, n, 10000):
        Q, R = np.linalg.qr(rng.normal(size=(10000, 2 * N, 2 * N)))
        Q = Q * np.sign(np.diagonal(R, axis1=1, axis2=2))[:, None, :]
        Q[np.linalg.det(Q) < 0, :, 0] *= -1
        out.append(np.abs(np.linalg.det(np.eye(2 * N) - Q)))
    return np.concatenate(out)
def sim(lam, la, T):
    m = np.floor(np.sqrt(2.0 ** la * lam / T) + 0.5); x = T * m * m
    return (x == 0).mean(), np.log2(x[x > 0]).mean()
def main():
    cv, fn = sys.argv[1], sys.argv[2]; D = defaultdict(list)
    for l in open(fn):
        if l[0] == '#': continue
        N, w, K, x, d = l.split(); K = int(K)
        D[2 ** K if cv == '37a' else 2 ** (K - 1)].append(int(x))
    st = {T: ((np.array(v) == 0).mean(), np.log2(np.array([a for a in v if a])).mean(), len(v)) for T, v in D.items()}
    best = None
    for N in NS:
        lam = sample(N); la = brentq(lambda t: sim(lam, t, 4)[1] - st[4][1], 0, 40)
        e = abs(sim(lam, la, 4)[0] - st[4][0])
        if best is None or e < best[0]: best = (e, N, la, lam)
    e, N, la, lam = best
    print('# curve', cv, 'file', fn); print(f'# fit at T = 4: N {N} log2 a {la:.3f}')
    print('# T count obs_zero obs_meanlog2x model_zero model_meanlog2x')
    for T in sorted(st):
        if st[T][2] >= 150:
            z, m = sim(lam, la, T); print(T, st[T][2], f'{st[T][0]:.4f}', f'{st[T][1]:.3f}', f'{z:.4f}', f'{m:.3f}')
if __name__ == '__main__':
    main()
