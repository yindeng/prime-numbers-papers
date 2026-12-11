"""Exp 705: grade out705.txt against pred705.txt (P1-P6). usage: grade705.py out705.txt"""
import sys, re
T = {}
for line in open(sys.argv[1]):
    m = re.match(r"l=\s*(\d+) e=([+-]1) (\w+)\s+omega=(\d) count\s+(\d+) zeros\s+(\d+) Z ([\d.]+) se ([\d.]+)", line)
    if m: T[(int(m[1]), int(m[2]), m[3], int(m[4]))] = (float(m[7]), float(m[8]), int(m[5]))
Z = lambda l, e, w: T[(l, e, 'sqf', w)]
chi = sum(((Z(l, 1, w)[0] - 1) / Z(l, 1, w)[1]) ** 2 for l in (5, 7, 11, 13, 17, 19, 23) for w in (1, 2, 3, 4))
print(f"P1: e = +1, 28 cells, chi^2 = {chi:.1f} (< 51): {'PASS' if chi < 51 else 'FAIL'}")
ok = True; s = []
for l in (5, 7, 11, 19):
    (z1, s1, _), (z4, s4, _) = Z(l, -1, 1), Z(l, -1, 4); d = z4 - z1; sd = (s1 ** 2 + s4 ** 2) ** 0.5
    s.append(f"l={l}: {z1:.4f} -> {z4:.4f} ({d / sd:+.1f} se)"); ok &= d > 3 * sd
print("P2:", "; ".join(s), 'PASS' if ok else 'FAIL')
zz = [Z(11, -1, w)[0] for w in (1, 2, 3, 4)]
print("P3: l = 11, omega 1-4:", zz, 'PASS' if all(a < b for a, b in zip(zz, zz[1:])) else 'FAIL')
a, b = Z(7, -1, 4)[0], Z(11, -1, 4)[0]
print(f"P4: omega = 4: l = 7 Z {a:.4f} in [1.15, 1.45], l = 11 Z {b:.4f} in [1.20, 1.55]:",
      'PASS' if 1.15 <= a <= 1.45 and 1.20 <= b <= 1.55 else 'FAIL')
z, se, _ = Z(11, -1, 1)
print(f"P5: l = 11, omega = 1: Z {z:.4f} ± {se:.4f} (< 0.99):", 'PASS' if z < 0.99 else 'FAIL')
ds = [Z(l, -1, 4)[0] - Z(l, -1, 1)[0] for l in (13, 17, 23)]
vs = [Z(l, -1, 4)[1] ** 2 + Z(l, -1, 1)[1] ** 2 for l in (13, 17, 23)]
m = sum(ds) / 3; sm = sum(vs) ** 0.5 / 3
print(f"P6: l = 13, 17, 23 mean Z(4) - Z(1) = {m:.4f} ± {sm:.4f} ({m / sm:.1f} se; > 2):", 'PASS' if m > 2 * sm else 'FAIL')
