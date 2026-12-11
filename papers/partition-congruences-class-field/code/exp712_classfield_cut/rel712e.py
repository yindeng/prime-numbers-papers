"""Exp 712 post hoc: in forced cells of class e = -1 (and for comparison unforced l | h), the distribution of
spt(n)/p(n) mod l and of spt(n)/((24n - 1) p(n)) mod l. usage: rel712e.py HFILE BINDIR l"""
import os, sys, collections, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import split_rank
H = np.fromfile(sys.argv[1], dtype=np.uint32).astype(np.int64); l = int(sys.argv[3])
def job(ns):
    return [(int(n), (lambda rs: None if rs is None else rs[1] < rs[0])(split_rank(24 * int(n) - 1, int(H[n]), l))) for n in ns]
if __name__ == '__main__':
    print(provenance_line())
    n = np.arange(len(H)); qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
    t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
    sel = np.nonzero((H > 0) & (H % l == 0) & (e == -1))[0]
    with Pool(4) as pool: res = [x for c in pool.map(job, [sel[k:k + 5000] for k in range(0, len(sel), 5000)]) for x in c]
    s = np.fromfile(f'{sys.argv[2]}/spt{l}.bin', dtype=np.uint8).astype(np.int64); p = np.fromfile(f'{sys.argv[2]}/p{l}.bin', dtype=np.uint8).astype(np.int64)
    for lab, want in (('forced', True), ('free', False)):
        f = np.array([k for k, fo in res if fo is want]); pp, ss = p[f], s[f]; nz = pp != 0
        rat = ss[nz] * np.array([pow(int(x), -1, l) for x in pp[nz]]) % l
        r2 = rat * np.array([pow(int((24 * k - 1) % l), -1, l) for k in f[nz]]) % l
        print(f"l={l} e=-1 {lab}: {len(f)} n; spt/p mod l: {sorted(collections.Counter(rat.tolist()).items())[:6]} ... top {collections.Counter(rat.tolist()).most_common(3)}; spt/((24n-1)p) top {collections.Counter(r2.tolist()).most_common(3)}")
