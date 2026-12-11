"""Exp 278: extrapolate the stationary-phase partial sums C_p(H) ~ C_inf - a/sqrt(H) from the two largest H (factor 4 apart): C_inf = C(H) + (C(H) - C(H/4)).
Usage: python3 extrap278.py sp278_out.txt"""
import re, sys
d = {}
for line in open(sys.argv[1]):
    m = re.match(r"b=(\d+) p=(\d+) H=(\d+) C_p\(partial\)=([-+.\d]+)", line)
    if m: d[(int(m[1]), int(m[2]), int(m[3]))] = float(m[4])
for b in sorted({k[0] for k in d}):
    for p in sorted({k[1] for k in d if k[0] == b}):
        Hs = sorted(k[2] for k in d if k[:2] == (b, p)); H1, H2 = Hs[-2], Hs[-1]
        c1, c2 = d[(b, p, H1)], d[(b, p, H2)]
        print(f"b={b} c={b+1}/{b} p={p:2d}  C({H2})={c2:+.5f}  extrapolated C_p={c2 + (c2 - c1) * (H1 / H2) ** 0.5 / (1 - (H1 / H2) ** 0.5):+.4f}")
