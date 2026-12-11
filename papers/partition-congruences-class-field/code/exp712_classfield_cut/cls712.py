"""Exp 712: p(n) and spt(n) mod l in the cells of exps 701/704's class-field condition. For squarefree N = 24n - 1
with l | h(-N): (r, s) = primelab.binforms.split_rank(N, h, l); "forced" = s < r (the classes above 2 and 3 do not
generate Cl/Cl^l). e = ((1 - 24n)/l). Cells: l !| h; l || h or l^2 | h, forced or free.
usage: cls712.py HFILE BINDIR L1,L2,... RANGES [workers]
  HFILE: uint32 h(-N) per n (0 = N not squarefree), from h712.c; BINDIR: lib sptmod output (spt<l>.bin, p<l>.bin);
  RANGES: e.g. 0:12000000,12000000:16000000 (n0 < n <= n1)."""
import os, sys, collections
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import leg, split_rank
H = np.fromfile(sys.argv[1], dtype=np.uint32)
bdir = sys.argv[2]; L = tuple(int(x) for x in sys.argv[3].split(','))
RANGES = [tuple(int(x) for x in r.split(':')) for r in sys.argv[4].split(',')]
W = int(sys.argv[5]) if len(sys.argv) > 5 else 4
SPT = {l: np.fromfile(f'{bdir}/spt{l}.bin', dtype=np.uint8) for l in L}
PP = {l: np.fromfile(f'{bdir}/p{l}.bin', dtype=np.uint8) for l in L}


def work(job):
    ri, l, ns = job
    C = collections.Counter(); fails = 0
    for n in ns:
        n = int(n); h = int(H[n]); N = 24 * n - 1
        e = leg(1 - 24 * n, l)
        if e == 0: continue
        zs, zp = SPT[l][n] == 0, PP[l][n] == 0
        if h % l: cell = 'l!|h'
        else:
            rs = split_rank(N, h, l)
            if rs is None: cell = 'fail'; fails += 1
            else:
                r, s = rs; cell = ('l||h ' if h % (l * l) else 'l^2|h ') + ('forced' if s < r else 'free')
        C[(ri, l, e, cell, 'spt', bool(zs))] += 1; C[(ri, l, e, cell, 'p', bool(zp))] += 1
    return C


if __name__ == '__main__':
    jobs = []
    for ri, (n0, n1) in enumerate(RANGES):
        idx = np.nonzero(H[n0 + 1:n1 + 1])[0] + n0 + 1
        for l in L:
            # only n with l | h need split_rank; the rest are counted in bulk below
            sel = idx[H[idx] % l == 0]
            for k in range(0, len(sel), 20000): jobs.append((ri, l, sel[k:k + 20000]))
    C = collections.Counter()
    with Pool(W) as pool:
        for c in pool.imap_unordered(work, jobs): C.update(c)
    # bulk cell l !| h (no class-group work needed): e from (1 - 24n | l) via n mod l
    for ri, (n0, n1) in enumerate(RANGES):
        idx = np.nonzero(H[n0 + 1:n1 + 1])[0] + n0 + 1
        for l in L:
            m = idx[H[idx] % l != 0]
            ev = np.array([leg((1 - 24 * k) % l, l) for k in range(l)])[m % l]
            for e in (-1, 1):
                mm = m[ev == e]
                for st, arr in (('spt', SPT[l]), ('p', PP[l])):
                    z = int(np.sum(arr[mm] == 0)); C[(ri, l, e, 'l!|h', st, True)] += z; C[(ri, l, e, 'l!|h', st, False)] += len(mm) - z
    print(provenance_line())
    print("# cls712: range l e cell stat count zeros Z=l*share se")
    for ri, (n0, n1) in enumerate(RANGES):
        for l in L:
            for e in (-1, 1):
                for cell in ('l!|h', 'l||h forced', 'l||h free', 'l^2|h forced', 'l^2|h free', 'fail'):
                    for st in ('p', 'spt'):
                        z = C[(ri, l, e, cell, st, True)]; t = z + C[(ri, l, e, cell, st, False)]
                        if t:
                            s = z / t
                            print(f"R ({n0},{n1}] l={l} e={e:+d} {cell:13s} {st:3s} count {t:9d} zeros {z:8d} Z {l*s:.4f} se {l*(s*(1-s)/t)**0.5:.4f}")
