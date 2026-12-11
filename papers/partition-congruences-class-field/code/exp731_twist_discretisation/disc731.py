"""Exp 731: discretisation model for twist central values. One log-normal variable L (log2 L ~ N(mu, s^2)) for all
Tamagawa classes; observed x = T m^2 with m = round(sqrt(L / T)) (m = 0: vanishing). Effective T: 37a T = 2^K
(x = T m^2), 66a T = 2^(K-1) (x = 2^(K-1) m^2, exp 727). (mu, s) fitted at T = 4 to the class's vanishing share and
mean log2 x (nonzero), then the model is evaluated at every class with >= 150 twists.
usage: python3 disc731.py CURVE TWISTFAM_OUTPUT"""
import sys
from collections import defaultdict
import numpy as np
from scipy.optimize import minimize
Z = np.random.default_rng(731).normal(size=400000)
def sim(mu, s, T):
    L = 2 ** (mu + s * Z); m = np.floor(np.sqrt(L / T) + 0.5); x = T * m * m; nz = x[x > 0]
    return (x == 0).mean(), np.log2(nz).mean()
def fit(z0, m0, T):
    f = lambda t: ((sim(t[0], abs(t[1]), T)[0] - z0) * 20) ** 2 + (sim(t[0], abs(t[1]), T)[1] - m0) ** 2
    r = minimize(f, [5.0, 3.0], method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-8)); return r.x[0], abs(r.x[1])
def main():
    cv, fn = sys.argv[1], sys.argv[2]; D = defaultdict(list)
    for l in open(fn):
        if l[0] == '#': continue
        N, w, K, x, d = l.split(); K = int(K)
        D[2 ** K if cv == '37a' else 2 ** (K - 1)].append(int(x))
    st = {T: ((np.array(v) == 0).mean(), np.log2(np.array([a for a in v if a])).mean(), len(v)) for T, v in D.items()}
    mu, s = fit(st[4][0], st[4][1], 4)
    print('# curve', cv, 'file', fn); print(f'# fit at T = 4: mu {mu:.3f} s {s:.3f}')
    print('# T count obs_zero obs_meanlog2x model_zero model_meanlog2x')
    for T in sorted(st):
        if st[T][2] >= 150:
            z, m = sim(mu, s, T); print(T, st[T][2], f'{st[T][0]:.4f}', f'{st[T][1]:.3f}', f'{z:.4f}', f'{m:.3f}')
if __name__ == '__main__':
    main()
