"""Exp 712: grade pred712.txt from out712.txt (cls712 lines). usage: grade712.py out712.txt"""
import sys, collections
C = collections.defaultdict(lambda: [0, 0])   # (range, l, e, stat) -> [count, zeros] over forced cells
for line in open(sys.argv[1]):
    if not line.startswith('R ') or 'forced' not in line: continue
    t = line.split(); rng = t[1]; l = int(t[2][2:]); e = int(t[3][2:]); st = t[6]
    C[(rng, l, e, st)][0] += int(t[8]); C[(rng, l, e, st)][1] += int(t[10])
ALL, OLD, NEW = None, '(0,12000000]', '(12000000,16000000]'
def tot(l, e, st, rngs):
    c = sum(C[(r, l, e, st)][0] for r in rngs); z = sum(C[(r, l, e, st)][1] for r in rngs); return c, z
both = (OLD, NEW)
def nothing(ls, e, st, label):
    ok = True; zs = 0; ex = 0.0
    for l in ls:
        c, z = tot(l, e, st, both); zs += z; ex += c / l
        flag = c < 10 or z / c < 0.5; ok &= flag
        print(f"  {label} l={l}: forced {c}, zeros {z}, share {z/c if c else float('nan'):.3f}, Z {l*z/c if c else float('nan'):.2f}")
    Z = zs / ex if ex else float('nan'); ok &= 0.4 <= Z <= 2.0
    print(f"  pooled zeros {zs}, expected without a rule {ex:.1f}, Z {Z:.2f}")
    return ok
print("P1 p(n), e = -1, forced, l >= 17, n <= 1.6e7:")
p1 = nothing((17, 19, 23, 29, 31, 37, 41, 43, 47), -1, 'p', 'p')
print(f"P1: {'PASS' if p1 else 'FAIL'}")
print("P2 spt(n), e = +1, forced, l = 37 ... 47, n <= 1.6e7:")
p2 = nothing((37, 41, 43, 47), +1, 'spt', 'spt')
print(f"P2: {'PASS' if p2 else 'FAIL'}")
c3 = [(l,) + tot(l, +1, 'spt', (NEW,)) for l in (17, 19, 23)]
p3 = all(c == z for _, c, z in c3) and sum(c for _, c, _ in c3) >= 5
print(f"P3 spt e = +1 forced, l = 17, 19, 23 on (1.2e7, 1.6e7]: " + ", ".join(f"l={l} {z}/{c}" for l, c, z in c3) + f": {'PASS' if p3 else 'FAIL'}")
c4 = [(l,) + tot(l, -1, 'p', (NEW,)) for l in (5, 7, 13)]
p4 = all(c == z for _, c, z in c4)
print(f"P4 p e = -1 forced, l = 5, 7, 13 on (1.2e7, 1.6e7]: " + ", ".join(f"l={l} {z}/{c}" for l, c, z in c4) + f": {'PASS' if p4 else 'FAIL'}")
