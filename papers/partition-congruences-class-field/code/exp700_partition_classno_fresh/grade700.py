"""Exp 700: grade pred700.txt from a pc700 output. usage: grade700.py out700.txt"""
import sys, math, re
T = {}
for l in open(sys.argv[1]):
    m = re.match(r"T l=(\d+) e=([+-]1) (l\|h |l!\|h) count (\d+) zeros (\d+)", l)
    if m: T[(int(m[1]), int(m[2]), m[3].strip())] = (int(m[4]), int(m[5]))
def Z(l, e, k):
    c, z = T[(l, e, k)]; s = z / c; return l * s, l * math.sqrt(s * (1 - s) / c)
def diff(l, e):
    a, sa = Z(l, e, 'l|h'); b, sb = Z(l, e, 'l!|h'); se = math.hypot(sa, sb); return a, b, (a - b) / se
a, b, z = diff(7, -1)
print(f"P1 l=7 e=-1: Z(7|h) {a:.4f}, Z(7!|h) {b:.4f}, difference {z:+.2f} SE; need >= 3 SE and Z(7|h) >= 1.06: {'PASS' if z >= 3 and a >= 1.06 else 'FAIL'}")
a, b, z = diff(13, -1)
print(f"P2 l=13 e=-1: Z(13|h) {a:.4f}, Z(13!|h) {b:.4f}, difference {z:+.2f} SE; need >= 2 SE: {'PASS' if z >= 2 else 'FAIL'}")
a, b, z = diff(5, -1)
print(f"P3 l=5 e=-1: Z(5|h) {a:.4f} >= 1.10, Z(5!|h) {b:.4f} in [0.98,1.02]: {'PASS' if a >= 1.10 and 0.98 <= b <= 1.02 else 'FAIL'}")
ok = True
for l in (5, 7, 13):
    a, b, z = diff(l, 1); ok &= abs(z) <= 3; print(f"   P4 l={l} e=+1: Z(l|h) {a:.4f} - Z(l!|h) {b:.4f}: {z:+.2f} SE")
print(f"P4 square class within 3 SE: {'PASS' if ok else 'FAIL'}")
z7 = Z(7, -1, 'l|h')[0]; z5 = Z(5, -1, 'l|h')[0]
print(f"P5 Z(7|h) {z7:.4f} >= 1.064 and Z(5|h) {z5:.4f} >= 1.111: {'PASS' if z7 >= 1.064 and z5 >= 1.111 else 'FAIL'}")
