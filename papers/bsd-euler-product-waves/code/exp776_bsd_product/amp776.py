"""Exp 776 post hoc: size of the error wave per curve.  A = 2 sum_{g>0} 1/g^2 (mean square of F1; zeros <= 300 from
zeros776.txt plus the tail from the zero density log(N g^2/(4 pi^2))/(2 pi)), first zero g1, and g1's share of A.
Expected relative error of the BSD product at x is about sqrt(A)/ln x."""
import math
cur = {int(l.split()[1]): int(l.split()[0]) for l in open("curves776.txt") if l[0] != "#"}
print("# N rank g1 A rms(F1) share_of_g1 rel_err_at_1e8")
for l in open("zeros776.txt"):
    f = l.split(); N = int(f[0]); g = [float(x) for x in f[1:]]
    s = sum(1 / x ** 2 for x in g); tail = math.log(N * 300 ** 2 / (4 * math.pi ** 2)) / (2 * math.pi) / 300
    A = 2 * (s + tail)
    print(f"{N} {cur[N]} {g[0]:.4f} {A:.3f} {math.sqrt(A):.3f} {1 / g[0] ** 2 / (s + tail):.2f} {math.sqrt(A) / math.log(1e8):.3f}")
