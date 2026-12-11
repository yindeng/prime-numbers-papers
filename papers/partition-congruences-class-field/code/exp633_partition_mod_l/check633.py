"""Exp 633 check: p(n) by exact big integers (pentagonal recurrence) for n <= 20000, reduced mod l, against
pml633's class histograms.  Usage: pml633 20000 0 5 7 11 13 17 19 23 29 > c.txt; check633.py c.txt"""
import sys
N = 20000; p = [1] + [0] * N; pent = []; k = 1
while k * (3 * k - 1) // 2 <= N:
    s = 1 if k % 2 else -1; pent.append((k * (3 * k - 1) // 2, s))
    if k * (3 * k + 1) // 2 <= N: pent.append((k * (3 * k + 1) // 2, s))
    k += 1
pent.sort()
for n in range(1, N + 1):
    p[n] = sum(s * p[n - g] for g, s in pent if g <= n)
assert p[100] == 190569292 and p[200] == 3972999029388
bad = 0
for line in open(sys.argv[1]):
    a = line.split()
    if a[0] != 'H': continue
    l, e = int(a[1]), int(a[2]); h = [0] * l
    for n in range(1, N + 1):
        m = (1 - 24 * n) % l; leg = 0 if m == 0 else (1 if pow(m, (l - 1) // 2, l) == 1 else -1)
        if leg == e: h[p[n] % l] += 1
    bad += h != list(map(int, a[3:]))
print("class histograms compared:", sum(1 for x in open(sys.argv[1]) if x.startswith('H')), "mismatches:", bad)
