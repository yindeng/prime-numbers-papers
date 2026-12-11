"""Exp 712 post hoc: in forced cells (split_rank s < r) of class e = -1, how often 12 spt + (24n - 1) p = 0 mod l,
and how often p = 0 and spt = 0 together. usage: rel712d.py HFILE BINDIR l,... [workers]"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import split_rank
H = np.fromfile(sys.argv[1], dtype=np.uint32).astype(np.int64)
def job(a):
    l, ns = a; out = []
    for n in ns:
        n = int(n); rs = split_rank(24 * n - 1, int(H[n]), l)
        if rs is not None and rs[1] < rs[0]: out.append(n)
    return l, out
if __name__ == '__main__':
    print(provenance_line())
    L = list(map(int, sys.argv[3].split(','))); W = int(sys.argv[4]) if len(sys.argv) > 4 else 4
    jobs = []
    for l in L:
        n = np.arange(len(H)); qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
        t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
        sel = np.nonzero((H > 0) & (H % l == 0) & (e == -1))[0]
        jobs += [(l, sel[k:k + 5000]) for k in range(0, len(sel), 5000)]
    forced = {l: [] for l in L}
    with Pool(W) as pool:
        for l, o in pool.imap_unordered(job, jobs): forced[l] += o
    for l in L:
        s = np.fromfile(f'{sys.argv[2]}/spt{l}.bin', dtype=np.uint8).astype(np.int64); p = np.fromfile(f'{sys.argv[2]}/p{l}.bin', dtype=np.uint8).astype(np.int64)
        f = np.array(sorted(forced[l])); r = (12 * s[f] + (24 * f - 1) % l * p[f]) % l
        print(f"l={l:2d} e=-1 forced {len(f)}: relation holds {np.sum(r == 0)} ({np.mean(r == 0):.3f}); p=0 {np.sum(p[f] == 0)}, spt=0 {np.sum(s[f] == 0)}, both {np.sum((p[f] == 0) & (s[f] == 0))}")
