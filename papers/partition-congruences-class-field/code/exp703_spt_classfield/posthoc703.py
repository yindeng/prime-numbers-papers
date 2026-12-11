"""Exp 703: spt(n) mod l against exp 701's class-field condition, in both classes e = ((1 - 24n)/l), and the relation
12 spt(n) + (24n - 1) p(n) = 0 mod l in the class e = -1.
usage: posthoc703.py DUMP BINDIR N0 N1 L1,L2,... (post hoc: cls703.py with the primes as an argument)
  DUMP: lines "n h ..." for squarefree N = 24n - 1 (exp 701's `pc701 N0 N1 dump`); BINDIR: spt703 output (n <= N1)."""
import os, sys, collections
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.binforms import power, prime_form, leg
dump, bdir, N0, N1 = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
L = tuple(int(x) for x in sys.argv[5].split(","))
S = {l: open(f'{bdir}/spt{l}.bin', 'rb').read() for l in L}; P = {l: open(f'{bdir}/p{l}.bin', 'rb').read() for l in L}
C = collections.Counter(); exc = []
for line in open(dump):
    r = line.split(); n, h = int(r[0]), int(r[1])
    if not N0 < n <= N1: continue
    N = 24 * n - 1
    for l in L:
        e = leg(1 - 24 * n, l)
        if e == 0: continue
        z = S[l][n] == 0
        if h % l: C[(l, e, 'l!|h', z)] += 1; continue
        if h % (l * l) == 0: C[(l, e, 'l^2|h', z)] += 1; continue
        I = (1, 1, (1 + N) // 4)
        k = power(prime_form(2, N), h // l, N) == I and power(prime_form(3, N), h // l, N) == I
        C[(l, e, 'l||h, 2,3 split' if k else 'l||h, other', z)] += 1
        if k and not z: exc.append((l, e, n, h, S[l][n]))
print(provenance_line())
print(f"# cls703: spt(n) mod l, squarefree N = 24n - 1, n in ({N0}, {N1}]; Z = l * zero share")
for l in L:
    for e in (-1, 1):
        for cell in ('l||h, 2,3 split', 'l||h, other', 'l^2|h', 'l!|h'):
            z = C[(l, e, cell, True)]; t = z + C[(l, e, cell, False)]
            if t: s = z / t; print(f"l={l:2d} e={e:+d} {cell:16s} count {t:8d} zeros {z:8d} Z {l*s:.4f} se {l*(s*(1-s)/t)**0.5:.4f}")
print(f"# exceptions (any l, either class, 2,3 split, spt(n) != 0): {len(exc)}")
for x in exc[:50]: print("EXC", *x)
for l in L:   # relation 12 spt + (24n - 1) p = 0 mod l, all n in range (not only squarefree)
    cnt = collections.Counter()
    for n in range(N0 + 1, N1 + 1):
        e = leg(1 - 24 * n, l)
        if e == 0: continue
        cnt[(e, (12 * S[l][n] + (24 * n - 1) * P[l][n]) % l == 0)] += 1
    for e in (-1, 1):
        print(f"REL l={l:2d} e={e:+d}: 12 spt(n) + (24n - 1) p(n) = 0 mod l for {cnt[(e, True)]} of {cnt[(e, True)] + cnt[(e, False)]} n")
