"""Exp 712 post hoc: share of n (N = 24n - 1 squarefree, e = -1) with 12 spt + (24n - 1) p = 0 mod l, split by l | h(-N).
usage: rel712b.py HFILE BINDIR l,..."""
import sys, numpy as np
H = np.fromfile(sys.argv[1], dtype=np.uint32).astype(np.int64)
for l in map(int, sys.argv[3].split(',')):
    s = np.fromfile(f'{sys.argv[2]}/spt{l}.bin', dtype=np.uint8).astype(np.int64)
    p = np.fromfile(f'{sys.argv[2]}/p{l}.bin', dtype=np.uint8).astype(np.int64)
    n = np.arange(len(H)); r = (12 * s + (24 * n - 1) % l * p) % l
    qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
    t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
    m = (H > 0) & (e == -1); a = m & (H % l == 0); b = m & (H % l != 0)
    print(f"l={l:2d} e=-1: l | h: {np.mean(r[a] == 0):.4f} of {a.sum()};  l !| h: {np.mean(r[b] == 0):.4f} of {b.sum()}  (chance {1/l:.4f})")
