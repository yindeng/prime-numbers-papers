"""Exp 124 analysis: P1-P4 of pred124.txt from the joint histograms.
usage: python3 ana124.py hist_dir  (reads hist_1e8.npz, hist_1e10.npz, hist_1e12.npz)
"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from sing124 import singular

HS = [1, 2, 6, 30]
K = 48
B = 10 ** 8
HEIGHTS = ['1e8', '1e10', '1e12']


def load(d, tag):
    return np.load(os.path.join(d, f'hist_{tag}.npz'))['N'].astype(float)  # [nsub, NH, K, K]


def sums(N, z, w):
    """A(z), B(w), P(z,w), sum |z|^{2a}, sum |zw|^2-weights for one table N[a,b]."""
    za = complex(z) ** np.arange(K); wb = complex(w) ** np.arange(K)
    A = N.sum(1) @ za; Bw = N.sum(0) @ wb; P = za @ N @ wb
    return A, Bw, P


def taylor(h, M=64, rad=1.0):
    """c_ij of S_{z,w}(h) at 0 by FFT on |z| = |w| = rad."""
    t = rad * np.exp(2j * np.pi * np.arange(M) / M)
    V = np.array([[singular(a, b, h) for b in t] for a in t])
    c = np.fft.fft2(V) / M ** 2
    return (c / np.outer(rad ** np.arange(M), rad ** np.arange(M))).real


def main(d):
    print(provenance_line())
    tabs = {t: load(d, t) for t in HEIGHTS}
    ok = {}

    # P1 real grid
    grid = [0.25, 0.5, 0.75, 1.25, 1.5]
    med = {}
    print('\nP1  real grid: max and median |R/S - 1| over 25 (z,w) x 4 h; null S=1 off >5%')
    for t in HEIGHTS:
        devs, nullbad = [], 0
        for k, h in enumerate(HS):
            N = tabs[t][:, k].sum(0)
            for z in grid:
                for w in grid:
                    A, Bw, P = sums(N, z, w)
                    S = singular(z, w, h).real
                    R = (P * B / (A * Bw)).real
                    devs.append(abs(R / S - 1)); nullbad += abs(R - 1) > 0.05
        devs = np.array(devs); med[t] = np.median(devs)
        print(f'  {t:>5}: max {devs.max():.2e}  median {med[t]:.2e}  null off>5%: {nullbad}/100')
        if t == '1e12':
            ok['P1a'] = devs.max() <= 0.01
            ok['P1c'] = nullbad > 50
    ok['P1b'] = med['1e12'] <= med['1e8']

    # P2 unit circle
    print('\nP2  unit circle: max |R/S - 1| over 16 points x 4 h')
    ang = [np.pi / 4, -np.pi / 4, np.pi / 2, -np.pi / 2]
    for t in HEIGHTS:
        devs = []
        for k, h in enumerate(HS):
            N = tabs[t][:, k].sum(0)
            for a in ang:
                for b in ang:
                    z, w = np.exp(1j * a), np.exp(1j * b)
                    A, Bw, P = sums(N, z, w)
                    devs.append(abs(P * B / (A * Bw) / singular(z, w, h) - 1))
        devs = np.array(devs)
        print(f'  {t:>5}: max {devs.max():.2e}  median {np.median(devs):.2e}')
        if t == '1e12':
            ok['P2'] = devs.max() <= 0.02

    # P3 parity line
    print('\nP3  w = -1: RMS over sub-windows of P/sqrt(sum|z|^2Omega), full-window ratio')
    p3a, p3b = True, True
    for t in HEIGHTS:
        for k, h in enumerate(HS):
            row = []
            for z in [0.5, 1, 1.5, 1j, -1]:
                sub = []
                for s in range(tabs[t].shape[0]):
                    N = tabs[t][s, k]
                    _, _, P = sums(N, z, -1)
                    sub.append(abs(P) / np.sqrt(N.sum(1) @ (abs(z) ** (2 * np.arange(K)))))
                rms = np.sqrt(np.mean(np.square(sub)))
                N = tabs[t][:, k].sum(0)
                _, _, P = sums(N, z, -1)
                full = abs(P) / np.sqrt(N.sum(1) @ (abs(z) ** (2 * np.arange(K))))
                row.append(f'{rms:.2f}/{full:.1f}')
                p3a &= 0.3 <= rms <= 3; p3b &= full < 30
            print(f'  {t:>5} h={h:<2} z=0.5,1,1.5,i,-1: ' + '  '.join(row))
    ok['P3a'], ok['P3b'] = p3a, p3b

    # P4 joint table from the Taylor coefficients
    print('\nP4  joint table a,b in 1..4 (cells with pred >= 1000): worst |N-pred| / max(4 sqrt(pred), 0.01 pred)')
    p4 = True
    for k, h in enumerate(HS):
        c = taylor(h)
        for t in HEIGHTS:
            N = tabs[t][:, k].sum(0)
            NA, NB = N.sum(1), N.sum(0)
            worst, cell, z11 = 0, None, None
            for a in range(1, 5):
                for b in range(1, 5):
                    pred = sum(c[i, j] * NA[a - i] * NB[b - j] for i in range(a + 1) for j in range(b + 1)) / B
                    if a == b == 1:
                        z11 = (N[1, 1], pred)
                    if pred < 1000:
                        continue
                    q = abs(N[a, b] - pred) / max(4 * np.sqrt(pred), 0.01 * pred)
                    if q > worst:
                        worst, cell = q, (a, b, N[a, b], pred)
            p4 &= worst <= 1
            print(f'  h={h:<2} {t:>5}: worst {worst:.2f} at {cell[:2]} (N={cell[2]:.0f}, pred={cell[3]:.0f});'
                  f'  prime pairs N={z11[0]:.0f} HL-pred={z11[1]:.0f}')
    ok['P4'] = p4
    print('\nverdicts:', ok)


if __name__ == '__main__':
    main(sys.argv[1])
