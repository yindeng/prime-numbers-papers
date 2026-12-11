"""Exp 701 post hoc (not registered): the l^2 | h cases. For each N with l^v || h (v >= 2), class e = -1, let
m = h / l^v and x2, x3 the l-components (x^m) of the classes above 2 and 3. Cells by the largest j with
x2^(l^j) = x3^(l^j) = 1 ... reported as: both trivial (j = 0); both killed by l^1, l^2, ...; zero shares per cell.
usage: posthoc701.py DUMP"""
import sys, collections
from cls701 import power, prime_form, leg
L = (5, 7, 13); C = collections.Counter()
for line in open(sys.argv[1]):
    r = list(map(int, line.split())); n, h = r[0], r[1]; N = 24 * n - 1
    for i, l in ((0, 5), (1, 7), (3, 13)):
        if h % (l * l) or leg(1 - 24 * n, l) != -1: continue
        v = 0; m = h
        while m % l == 0: m //= l; v += 1
        I = (1, 1, (1 + N) // 4); x2 = power(prime_form(2, N), m, N); x3 = power(prime_form(3, N), m, N)
        j = 0
        while not ((x2 == I or x2 is None) and (x3 == I or x3 is None)):
            x2 = power(x2, l, N); x3 = power(x3, l, N); j += 1
        C[(l, v, j, r[2 + i] == 0)] += 1
print("# l^v || h, v >= 2, e = -1: j = least j with (x2, x3)^(l^j) trivial (x = l-component of the classes above 2, 3)")
for l in L:
    for v in sorted({k[1] for k in C if k[0] == l}):
        for j in range(0, v + 1):
            z = C[(l, v, j, True)]; t = z + C[(l, v, j, False)]
            if t: print(f"l={l:2d} v={v} j={j}: count {t:6d} zero share {z/t:.3f}")
