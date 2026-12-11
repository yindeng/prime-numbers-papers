"""Exp 712 post hoc: forced cells pooled over both ranges for every (l, e, stat), and unforced cells' Z."""
import collections
F = collections.defaultdict(lambda: [0, 0]); U = collections.defaultdict(lambda: [0, 0])
for line in open('out712.txt'):
    if not line.startswith('R '): continue
    t = line.split(); l = int(t[2][2:]); e = int(t[3][2:]); st = t[-9]; c, z = int(t[-7]), int(t[-5])
    D = F if 'forced' in line else U
    D[(l, e, st)][0] += c; D[(l, e, st)][1] += z
print("# l e stat | forced count zeros Z | other cells count Z")
for l in (5, 7, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
    for e in (-1, 1):
        for st in ('p', 'spt'):
            c, z = F[(l, e, st)]; c2, z2 = U[(l, e, st)]
            print(f"l={l:2d} e={e:+d} {st:3s} | {c:6d} {z:6d} {l*z/c if c else float('nan'):6.2f} | {c2:9d} {l*z2/c2:.4f}")
