"""Exp 725 (alpha side): Z = 11 * zero share of alpha(n) mod 11 for squarefree N = 24n - 1, (-N|11) = -1, q exactly
dividing N, split by the genus value G at q (as share725.py). usage: python3 z725.py A11_BIN NMIN NMAX q1,q2,..."""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
def lg(x, p): x %= p; return 0 if x == 0 else (1 if pow(x, (p - 1) // 2, p) == 1 else -1)
def main():
    abin, N0, N1 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); Q = [int(x) for x in sys.argv[4].split(',')]
    print(primelab.provenance_line())
    n = np.arange(N0, N1 + 1, dtype=np.int64); N = 24 * n - 1
    a = np.fromfile(abin, np.uint8)[N0:N1 + 1]; z = a == 0
    sqf = np.ones(len(n), bool); lim = int((24 * N1) ** 0.5) + 1
    sieve = np.ones(lim + 1, bool); sieve[:2] = False
    for i in range(2, int(lim ** 0.5) + 1):
        if sieve[i]: sieve[i * i::i] = False
    for p in np.nonzero(sieve)[0]:
        p = int(p)
        if p < 5: continue
        st = (pow(24, -1, p * p) - N0) % (p * p); sqf[st::p * p] = False
    qr = np.zeros(11, np.int8); qr[[x * x % 11 for x in range(1, 11)]] = 1
    r = (-N) % 11; cls = (r != 0) & (qr[r] == 0)
    print('# q  G=-1: count Z se | G=+1: count Z se | diff (G=+1 minus G=-1) se')
    for q in Q:
        qs = q if q % 4 == 1 else -q
        div = (N % q == 0) & (N % (q * q) != 0) & cls & sqf
        G = np.array([0] + [lg(x, q) for x in range(1, q)])[((-N) // qs) % q]
        out = []
        for g in (-1, 1):
            sel = div & (G == g); t = int(sel.sum()); p = z[sel].mean(); out.append((t, 11 * p, 11 * (p * (1 - p) / t) ** 0.5))
        d = out[1][1] - out[0][1]; sd = (out[0][2] ** 2 + out[1][2] ** 2) ** 0.5
        print(q, out[0][0], f'{out[0][1]:.4f}', f'{out[0][2]:.4f}', out[1][0], f'{out[1][1]:.4f}', f'{out[1][2]:.4f}', f'{d:+.4f}', f'{sd:.4f}', flush=True)
if __name__ == '__main__':
    main()
