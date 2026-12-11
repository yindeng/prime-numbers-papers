"""Exp 730 grading of out730.txt against pred730.txt."""
z, zd, mu = [], [], {}
cur = None
for l in open('out730.txt'):
    if l.startswith('# curve'): cur = l.split()[2]; continue
    if l[0] == '#': continue
    t = l.split(); mu.setdefault(cur, []).append((int(t[0]), float(t[2])))
    r = t[4:]
    for i in range(0, len(r), 5): z.append(float(r[i + 3])); zd.append(float(r[i + 4]))
n = len(z); ok = sum(abs(a) <= 2.5 for a in z); need = 27 if n == 30 else -(-9 * n // 10)
print(f'cells {n}; max |z| {max(map(abs, z)):.2f}')
print(f'P1 |z| <= 2.5 in {ok}/{n} (need {need})', 'PASS' if ok >= need else 'FAIL')
s, sd = sum(a * a for a in z), sum(a * a for a in zd)
print(f'P2 sum z^2 = {s:.1f}', 'PASS' if s <= 60 else 'FAIL')
print(f'P3 sum z_delaunay^2 = {sd:.1f}; ratio {sd/s:.1f}', 'PASS' if s <= sd / 5 else 'FAIL')
dec = all(all(a[1] > b[1] for a, b in zip(v, v[1:])) for v in mu.values())
print('P4 mu by K', mu, 'PASS' if dec else 'FAIL')
