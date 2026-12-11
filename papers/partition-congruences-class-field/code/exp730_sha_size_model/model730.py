"""Exp 730: size-only model for the odd part m of sqrt(Sha) in rank-0 twists (37a, 66a), per Tamagawa class K.
Model: P(m) proportional to (1/m) * exp(-(log m - mu)^2 / (2 s^2)) on odd m < 4000; (mu, s) set so that the model's
mean and sd of log m equal the data's. Predicts P(l | m) for l = 3, 5, 7, 11, 13 and compares with the data and with the
constant Delaunay rate 1/l + 1/l^3.  usage: python3 model730.py CURVE TWISTFAM_OUTPUT [MINCOUNT]"""
import sys, math
from collections import defaultdict
import numpy as np
from scipy.optimize import least_squares
MM = np.arange(1, 4000, 2); W = 1.0 / MM; LG = np.log(MM); LS = (3, 5, 7, 11, 13)
def load(cv, fn):
    D = defaultdict(list)
    for l in open(fn):
        if l[0] == '#': continue
        N, w, K, x, d = l.split(); K = int(K); x = int(x)
        if x == 0: continue
        m = math.isqrt(x >> K) if cv == '37a' else math.isqrt(x) >> ((K - 1) // 2)
        while m % 2 == 0: m //= 2
        D[K].append(m)
    return D
def model(mu, s):
    p = W * np.exp(-0.5 * ((LG - mu) / s) ** 2); return p / p.sum()
def mfit(ms):
    lm = np.log(ms); a, b = lm.mean(), lm.std()
    def r(t):
        p = model(t[0], math.exp(t[1])); m1 = (p * LG).sum(); return [m1 - a, ((p * LG ** 2).sum() - m1 ** 2) ** .5 - b]
    t = least_squares(r, [a, math.log(max(b, .3))]).x; return t[0], math.exp(t[1])
def main():
    cv, fn = sys.argv[1], sys.argv[2]; mc = int(sys.argv[3]) if len(sys.argv) > 3 else 150
    print('# curve', cv, 'file', fn, 'classes with >=', mc, 'nonzero twists')
    print('# K count mu s | per l: observed predicted z_model z_delaunay')
    for K, ms in sorted(load(cv, fn).items()):
        if len(ms) < mc: continue
        mu, s = mfit(ms); p = model(mu, s); out = [str(K), str(len(ms)), f'{mu:.3f}', f'{s:.3f}']
        for l in LS:
            pr = p[MM % l == 0].sum(); ob = sum(m % l == 0 for m in ms) / len(ms); dl = 1 / l + 1 / l ** 3
            z = (ob - pr) / (pr * (1 - pr) / len(ms)) ** .5 if 0 < pr < 1 else float('nan')
            zd = (ob - dl) / (dl * (1 - dl) / len(ms)) ** .5
            out += [f'{l}', f'{ob:.4f}', f'{pr:.4f}', f'{z:+.2f}', f'{zd:+.2f}']
        print(' '.join(out))
if __name__ == '__main__':
    main()
