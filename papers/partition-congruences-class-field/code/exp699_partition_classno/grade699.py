"""Exp 699: grade pred699.txt from a pc699 output. usage: grade699.py out699.txt"""
import sys, math, re
T = {}; B = {}
for l in open(sys.argv[1]):
    m = re.match(r"T l=(\d+) e=([+-]1) (l\|h |l!\|h) count (\d+) zeros (\d+)", l)
    if m: T[(int(m[1]), int(m[2]), m[3].strip())] = (int(m[4]), int(m[5]))
    m = re.match(r"B (\d) l=(\d+) e=([+-]1) (l\|h |l!\|h) count (\d+) share\*l ([\d.]+)", l)
    if m: B[(int(m[1]), int(m[2]), int(m[3]), m[4].strip())] = (int(m[5]), float(m[6]))
def Z(l, e, k):
    c, z = T[(l, e, k)]; s = z / c; return l * s, l * math.sqrt(s * (1 - s) / c)
z1, s1 = Z(5, -1, 'l|h'); z2, s2 = Z(5, -1, 'l!|h')
print(f"P1 l=5 e=-1 5|h: Z {z1:.4f} +- {s1:.4f} >= 1.06: {'PASS' if z1 >= 1.06 else 'FAIL'}")
print(f"P2 l=5 e=-1 5!|h: Z {z2:.4f} +- {s2:.4f} in [0.98,1.03]: {'PASS' if 0.98 <= z2 <= 1.03 else 'FAIL'}")
ok = True
for l, e in ((5, 1), (7, -1), (7, 1), (13, -1), (13, 1)):
    a, sa = Z(l, e, 'l|h'); b, sb = Z(l, e, 'l!|h'); d = a - b; se = math.hypot(sa, sb); ok &= abs(d) <= 3 * se
    print(f"   P3 l={l} e={e:+d}: Z(l|h) {a:.4f} - Z(l!|h) {b:.4f} = {d:+.4f} ({d/se:+.2f} SE)")
print(f"P3 all five within 3 SE: {'PASS' if ok else 'FAIL'}")
bz = [B[(k, 5, -1, 'l|h')][1] for k in range(4)]
print(f"P4 l=5 e=-1 5|h by block: {bz} all >= 1.04: {'PASS' if min(bz) >= 1.04 else 'FAIL'}")
