"""Exp 704: spt(n) mod l against exp 701's general-rank class-field condition, both classes e = ((1 - 24n)/l).
For squarefree N = 24n - 1 with l | h(-N): (r, s) = binforms.split_rank(N, h, l) (r = l-rank, s = rank of the image of
the classes above 2 and 3 in Cl/Cl^l); "forced" means s < r. Cells: l || h or l^2 | h, forced or not; l !| h.
usage: cls704.py DUMP BINDIR N0 N1 L1,L2,... [workers]
  DUMP: lines "n h ..." for squarefree N (exp 701's `pc701 N0 N1 dump`); BINDIR: lib sptmod output (n <= N1)."""
import os, sys, collections
from multiprocessing import Pool
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import power, prime_form, leg, split_rank
dump, bdir, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
L = tuple(int(x) for x in sys.argv[5].split(',')); W = int(sys.argv[6]) if len(sys.argv) > 6 else 4
S = {l: open(f'{bdir}/spt{l}.bin', 'rb').read() for l in L}


def work(rows):
    C = collections.Counter(); exc = []; mism = 0
    for n, h in rows:
        N = 24 * n - 1
        for l in L:
            e = leg(1 - 24 * n, l)
            if e == 0: continue
            z = S[l][n] == 0
            if h % l: C[(l, e, 'l!|h', z)] += 1; continue
            rs = split_rank(N, h, l)
            if rs is None: C[(l, e, 'fail', z)] += 1; continue
            r, s = rs; forced = s < r; v = 'l||h' if h % (l * l) else 'l^2|h'
            if v == 'l||h':   # cross-check with exp 701's test: both classes l-th powers
                I = (1, 1, (1 + N) // 4)
                k = power(prime_form(2, N), h // l, N) == I and power(prime_form(3, N), h // l, N) == I
                mism += k != forced
            C[(l, e, f'{v} r={r} ' + ('forced' if forced else 'free'), z)] += 1
            if forced and not z: exc.append((l, e, n, h, r, s, S[l][n]))
    return C, exc, mism


if __name__ == '__main__':
    rows = []
    for line in open(dump):
        r = line.split(); n = int(r[0])
        if N0 < n <= N1: rows.append((n, int(r[1])))
    chunks = [rows[i::64] for i in range(64)]
    C = collections.Counter(); exc = []; mism = 0
    with Pool(W) as pool:
        for c, x, m in pool.imap_unordered(work, chunks): C.update(c); exc += x; mism += m
    print(provenance_line())
    print(f"# cls704: spt(n) mod l, squarefree N = 24n - 1, n in ({N0}, {N1}] ({len(rows)} n); Z = l * zero share")
    print(f"# l || h: split_rank's 'forced' differs from exp 701's l-th-power test in {mism} cases")
    cells = sorted({k[2] for k in C}, key=lambda c: (c != 'l!|h', c))
    for l in L:
        for e in (-1, 1):
            for cell in cells:
                z = C[(l, e, cell, True)]; t = z + C[(l, e, cell, False)]
                if t: s = z / t; print(f"l={l:2d} e={e:+d} {cell:22s} count {t:8d} zeros {z:8d} Z {l*s:.4f} se {l*(s*(1-s)/t)**0.5:.4f}")
    exc.sort(key=lambda x: (x[0], x[1], x[2]))
    print(f"# forced cases with spt(n) != 0 mod l: {len(exc)}")
    for l in L:
        for e in (-1, 1):
            k = sum(1 for x in exc if x[0] == l and x[1] == e)
            if k: print(f"EXCCOUNT l={l} e={e:+d} {k}")
    for x in exc[:200]: print("EXC", *x)
