"""Exp 701: grade pred701.txt from out701.txt (cls701 output). usage: grade701.py out701.txt"""
import sys, re
T = {}
for l in open(sys.argv[1]):
    m = re.match(r"l=\s*(\d+) e=([+-]1) (.{16}) count\s+(\d+) zeros\s+(\d+) Z ([\d.]+)", l)
    if m: T[(int(m[1]), int(m[2]), m[3].strip())] = (int(m[4]), int(m[5]), float(m[6]))
    m = re.match(r"# exceptions .*: (\d+)", l)
    if m: nexc = int(m[1])
c = [T[(l, -1, 'l||h, 2,3 split')] for l in (5, 7, 13)]
print(f"P1 forced cells (l = 5, 7, 13): {[(x[1], x[0]) for x in c]} zeros/count; exceptions {nexc}: {'PASS' if nexc == 0 and all(x[0] == x[1] for x in c) else 'FAIL'}")
ok = True
for l, (lo, hi) in ((5, (0.97, 1.03)), (7, (0.96, 1.04)), (13, (0.94, 1.06))):
    z = T[(l, -1, 'l||h, other')][2]; ok &= lo <= z <= hi; print(f"   P2 l={l}: Z {z:.4f} in [{lo}, {hi}]")
print(f"P2: {'PASS' if ok else 'FAIL'}")
z = T[(5, 1, 'l||h, 2,3 split')][2]; print(f"P3 l=5 e=+1 split: Z {z:.4f} in [0.7, 1.3]: {'PASS' if 0.7 <= z <= 1.3 else 'FAIL'}")
t, zz, _ = T[(11, -1, 'l||h, 2,3 split')]; print(f"P4 l=11 e=-1 split: zero share {zz/t:.4f} ({zz}/{t}) < 0.5: {'PASS' if zz / t < 0.5 else 'FAIL'}")
