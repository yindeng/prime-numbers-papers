"""Exp 713: in cases e = ((1 - 24n)/l) = -1, N = 24n - 1 squarefree, l | h(-N), classify forced (binforms.split_rank
s < r) or free and count how often 6 spt(n) + (24n - 1) p(n) = 0 mod l (and the plain 12 spt + (24n - 1) p = 0).
usage: rel713.py BINDIR l,... n0:n1 HFILE:base [HFILE:base ...]   (HFILE holds uint32 h for n = base+1, base+2, ...; exp 712 h712 files start at n = 0, so base -1)"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import split_rank
bdir = sys.argv[1]; L = [int(x) for x in sys.argv[2].split(',')]; n0, n1 = (int(float(x)) for x in sys.argv[3].split(':'))
H = np.zeros(n1 + 1, np.int64)
for spec in sys.argv[4:]:
    f, base = spec.split(':'); a = np.fromfile(f, dtype=np.uint32).astype(np.int64); base = int(float(base))
    k = min(len(a), n1 - base); H[base + 1:base + 1 + k] = a[:k]
def job(a):
    l, ns = a
    return l, [(int(n), (lambda rs: -1 if rs is None else int(rs[1] < rs[0]))(split_rank(24 * int(n) - 1, int(H[n]), l))) for n in ns]
if __name__ == '__main__':
    print(provenance_line())
    print(f"# rel713: n in ({n0}, {n1}], e = -1, l | h; relation A: 6 spt + (24n-1) p = 0, B: 12 spt + (24n-1) p = 0 (mod l)")
    n = np.arange(n1 + 1); jobs = []; E = {}
    for l in L:
        qr = np.zeros(l, int); qr[[(k * k) % l for k in range(1, l)]] = 1
        t = (1 - 24 * n) % l; e = np.where(t == 0, 0, np.where(qr[t] == 1, 1, -1))
        sel = np.nonzero((n > n0) & (H > 0) & (H % l == 0) & (e == -1))[0]
        jobs += [(l, sel[k:k + 5000]) for k in range(0, len(sel), 5000)]
    R = {l: [] for l in L}
    with Pool(4) as pool:
        for l, o in pool.imap_unordered(job, jobs): R[l] += o
    for l in L:
        s = np.fromfile(f'{bdir}/spt{l}.bin', dtype=np.uint8).astype(np.int64); p = np.fromfile(f'{bdir}/p{l}.bin', dtype=np.uint8).astype(np.int64)
        for lab, v in (('forced', 1), ('free', 0), ('fail', -1)):
            f = np.array(sorted(k for k, x in R[l] if x == v), dtype=np.int64)
            if len(f) == 0: print(f"l={l:2d} {lab:6s} count 0"); continue
            A = (6 * s[f] + (24 * f - 1) % l * p[f]) % l == 0; B = (12 * s[f] + (24 * f - 1) % l * p[f]) % l == 0
            print(f"l={l:2d} {lab:6s} count {len(f):7d}  A {A.sum():7d} ({A.mean():.4f})  B {B.sum():7d} ({B.mean():.4f})  p=0 {(p[f]==0).sum()}  chance {1/l:.4f}")
            if lab == 'forced' and not A.all(): print(f"  first A failures: {f[~A][:10].tolist()}")
