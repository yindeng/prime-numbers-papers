"""Exp 712 post hoc: how often 12 spt(n) + (24n - 1) p(n) = 0 mod l, split by e = ((1 - 24n)/l), n <= NMAX.
usage: rel712.py BINDIR NMAX l,..."""
import sys, numpy as np
bdir, NMAX = sys.argv[1], int(float(sys.argv[2]))
for l in map(int, sys.argv[3].split(',')):
    s = np.fromfile(f'{bdir}/spt{l}.bin', dtype=np.uint8)[:NMAX + 1].astype(np.int64)
    p = np.fromfile(f'{bdir}/p{l}.bin', dtype=np.uint8)[:NMAX + 1].astype(np.int64)
    n = np.arange(NMAX + 1); r = (12 * s + (24 * n - 1) % l * p) % l
    qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
    t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
    out = [f"e={ee:+d}: {np.mean(r[(e == ee) & (n > 0)] == 0):.4f}" for ee in (-1, 1)]
    print(f"l={l:2d}  share with 12 spt + (24n-1) p = 0 mod l:  " + "  ".join(out) + f"   (chance {1/l:.4f})")
