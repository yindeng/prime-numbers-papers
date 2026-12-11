"""Exp 712 post hoc: in the class e = -1, how often spt(n) = 0 mod l given p(n) = 0 mod l, and vice versa (n <= NMAX).
usage: rel712c.py BINDIR NMAX l,..."""
import sys, numpy as np
NMAX = int(float(sys.argv[2]))
for l in map(int, sys.argv[3].split(',')):
    s = np.fromfile(f'{sys.argv[1]}/spt{l}.bin', dtype=np.uint8)[1:NMAX + 1]; p = np.fromfile(f'{sys.argv[1]}/p{l}.bin', dtype=np.uint8)[1:NMAX + 1]
    n = np.arange(1, NMAX + 1); qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
    t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
    for ee in (-1, 1):
        m = e == ee; a = (p == 0) & m; b = (s == 0) & m
        print(f"l={l:2d} e={ee:+d}: P(spt=0 | p=0) {np.mean(s[a] == 0):.4f} ({a.sum()}), P(p=0 | spt=0) {np.mean(p[b] == 0):.4f} ({b.sum()}), chance {1/l:.4f}")
