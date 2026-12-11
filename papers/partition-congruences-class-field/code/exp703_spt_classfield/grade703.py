"""Exp 703: grade pred703.txt from out703.txt. usage: grade703.py out703.txt"""
import sys, re
T = {}; R = {}
for l in open(sys.argv[1]):
    m = re.match(r"l=\s*(\d+) e=([+-]1) (.{16}) count\s+(\d+) zeros\s+(\d+) Z ([\d.]+)", l)
    if m: T[(int(m[1]), int(m[2]), m[3].strip())] = (int(m[4]), int(m[5]), float(m[6]))
    m = re.match(r"REL l=\s*(\d+) e=([+-]1): .* for (\d+) of (\d+) n", l)
    if m: R[(int(m[1]), int(m[2]))] = (int(m[3]), int(m[4]))
sp = lambda l, e: T[(l, e, 'l||h, 2,3 split')]
c = [sp(l, 1) for l in (5, 7, 13)]
print(f"P1 e=+1 split l=5,7,13: {[(x[1], x[0]) for x in c]}: {'PASS' if all(x[0] == x[1] for x in c) else 'FAIL'}")
x = sp(11, 1); print(f"P2 e=+1 split l=11: {x[1]}/{x[0]}: {'PASS' if x[0] == x[1] else 'FAIL'}")
c = [sp(l, -1) for l in (5, 7, 13)]; r = [R[(l, -1)] for l in (5, 7, 13)]
print(f"P3 e=-1 l=5,7,13: split {[(x[1], x[0]) for x in c]}; relation {r}: {'PASS' if all(x[0] == x[1] for x in c) and all(a == b for a, b in r) else 'FAIL'}")
x = sp(11, -1); print(f"P4 e=-1 split l=11: zero share {x[1]/x[0]:.4f} < 0.5: {'PASS' if x[1] / x[0] < 0.5 else 'FAIL'}")
ok = True
for l, (lo, hi) in ((5, (0.97, 1.03)), (7, (0.96, 1.04)), (11, (0.94, 1.06)), (13, (0.94, 1.06))):
    z = T[(l, 1, 'l||h, other')][2]; ok &= lo <= z <= hi; print(f"   P5 l={l} e=+1 other: Z {z:.4f} in [{lo}, {hi}]")
print(f"P5: {'PASS' if ok else 'FAIL'}")
