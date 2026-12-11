"""Exp 124 second round: P1/P2/P4 with the size-shift correction S(1 + c/L), L = log(x0 + B/2).
usage: python3 ana124b.py hist_dir height [height ...]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from ana124 import load, sums, B, HS
from corr124 import corrected


def taylor_corr(h, L, M=48, rad=0.8):
    t = rad * np.exp(2j * np.pi * np.arange(M) / M)
    V = np.array([[corrected(a, b, h, L) for b in t] for a in t])
    c = np.fft.fft2(V) / M ** 2
    return (c / np.outer(rad ** np.arange(M), rad ** np.arange(M))).real


def run(d, heights):
    print(provenance_line())
    grid = [0.25, 0.5, 0.75, 1.25, 1.5]
    ang = [np.pi / 4, -np.pi / 4, np.pi / 2, -np.pi / 2]
    res = {}
    for t in heights:
        x0 = float(t); L = np.log(x0 + B / 2)
        T = load(d, t)
        d1, d2, q4 = [], [], []
        for k, h in enumerate(HS):
            N = T[:, k].sum(0)
            for z in grid:
                for w in grid:
                    A, Bw, P = sums(N, z, w)
                    d1.append(abs((P * B / (A * Bw)) / corrected(z, w, h, L) - 1))
            for a in ang:
                for b in ang:
                    z, w = np.exp(1j * a), np.exp(1j * b)
                    A, Bw, P = sums(N, z, w)
                    d2.append(abs((P * B / (A * Bw)) / corrected(z, w, h, L) - 1))
            c = taylor_corr(h, L)
            NA, NB = N.sum(1), N.sum(0)
            for a in range(1, 5):
                for b in range(1, 5):
                    pred = sum(c[i, j] * NA[a - i] * NB[b - j] for i in range(a + 1) for j in range(b + 1)) / B
                    if pred >= 1000:
                        q4.append((abs(N[a, b] - pred) / max(4 * np.sqrt(pred), 0.01 * pred), h, a, b, N[a, b], pred))
        w4 = max(q4)
        res[t] = (max(d1), np.median(d1), max(d2), np.median(d2), w4[0])
        print(f'{t:>5} L={L:.2f}  P1 max {max(d1):.2e} med {np.median(d1):.2e} | P2 max {max(d2):.2e} med {np.median(d2):.2e}'
              f' | P4 worst {w4[0]:.2f} (h={w4[1]}, a,b={w4[2]},{w4[3]}, N={w4[4]:.0f}, pred={w4[5]:.0f})')
    return res


if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2:])
