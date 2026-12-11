"""Exp 704: grade out704.txt against pred704.txt (P0-P5). usage: grade704.py out704.txt"""
import sys, re, collections
T = collections.defaultdict(lambda: [0, 0]); mism = None; fail = 0
for line in open(sys.argv[1]):
    m = re.match(r"l=\s*(\d+) e=([+-]1) (.+?)\s+count\s+(\d+) zeros\s+(\d+)", line)
    if m:
        l, e, cell, t, z = int(m[1]), int(m[2]), m[3], int(m[4]), int(m[5])
        T[(l, e, cell)] = [t, z]
        if cell == 'fail': fail += t
    m = re.match(r"# l \|\| h: .* in (\d+) cases", line)
    if m: mism = int(m[1])
def pool(l, e, pred):
    t = z = 0
    for (a, b, c), (tt, zz) in T.items():
        if a == l and b == e and pred(c): t += tt; z += zz
    return t, z
forced = lambda c: c.endswith('forced'); free2 = lambda c: c.startswith('l^2|h') and c.endswith('free')
print(f"P0: mismatches {mism}, fail cells {fail}: {'PASS' if mism == 0 and fail == 0 else 'FAIL'}")
ok = True; s = []
for l in (5, 7, 11, 13, 17, 19, 23):
    t, z = pool(l, 1, forced); s.append(f"{l}: {z}/{t}"); ok &= t == z
print("P1: e = +1 forced all zero:", ", ".join(s), 'PASS' if ok else 'FAIL')
ok = True; s = []
for l in (5, 7, 13):
    t, z = pool(l, -1, forced); s.append(f"{l}: {z}/{t}"); ok &= t == z
print("P2: e = -1 forced all zero:", ", ".join(s), 'PASS' if ok else 'FAIL')
ok = True; s = []
for l, band in ((5, 0.03), (7, 0.05)):
    for e in (-1, 1):
        t, z = pool(l, e, free2); Z = l * z / t; se = l * ((z / t) * (1 - z / t) / t) ** 0.5
        s.append(f"l={l} e={e:+d}: Z {Z:.4f} ± {se:.4f} (n {t})"); ok &= abs(Z - 1) <= band
print("P3: l^2 | h not forced:", "; ".join(s), 'PASS' if ok else 'FAIL')
t = z = 0
for l in (29, 31): a, b = pool(l, 1, forced); t += a; z += b
print(f"P4: e = +1, l = 29, 31 forced: {z}/{t} zero", 'PASS' if t and z / t < 0.5 else 'FAIL')
t = z = 0
for l in (11, 17, 19, 23): a, b = pool(l, -1, forced); t += a; z += b
print(f"P5: e = -1, l = 11, 17, 19, 23 forced: {z}/{t} zero", 'PASS' if t and z / t < 0.5 else 'FAIL')
