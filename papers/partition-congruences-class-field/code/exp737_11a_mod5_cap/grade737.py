"""Exp 737: grade pred737.txt from out737.txt and h737.txt; writes cond737.txt (5 | h subset, x / 25) and runs exp 732's
rmt732.py on it unchanged. usage: python3 grade737.py > grade737.txt"""
import math, subprocess, sys
from collections import Counter
h = dict(tuple(map(int, l.split())) for l in open('h737.txt'))
rows = []
for l in open('out737.txt'):
    if l[0] == '#': continue
    N, w, K, x, d = l.split(); rows.append((int(N), int(w), int(K), int(x), l))
bad = [r for r in rows if (r[3] + h[r[0]] ** 2) % 5 or (h[r[0]] % 5 == 0 and r[3] % (25 * 2 ** r[2]))]
print(f'twists {len(rows)}; P1 exceptions {len(bad)} ->', 'PASS' if not bad else 'FAIL')
C = Counter((2 ** K, h[N] % 5 == 0, x == 0) for N, w, K, x, l in rows)
def sh(T):
    a, b, c = C[(T, True, True)], C[(T, True, False)], C[(T, False, False)]; n = a + b + c
    return (a + b) / n, n, a, a + b
p1, n1 = sh(1)[:2]; ok = True
for T in (1, 4, 16):
    p, n, z, m = sh(T); se = math.sqrt(p1 * (1 - p1) / n1 + p * (1 - p) / n)
    if T > 1: ok &= abs(p - p1) < 2 * se
    print(f'T {T}: n {n} share5|h {p:.4f} (diff from T=1 {p - p1:+.4f}, 2se {2 * se:.4f}) vanish|5|h {z}/{m} = {z / m:.4f} '
          f'vanish all {z / n:.4f}')
pool = sum(C[k] for k in C if k[1]) / len(rows)
print(f'pooled share {pool:.4f}; P2', 'PASS' if ok and 0.20 <= pool <= 0.26 else 'FAIL')
with open('cond737.txt', 'w') as o:
    o.write('# exp 737: twists of out737.txt with 5 | h(-N), x replaced by x / 25\n# N omega log2T x dev\n')
    for N, w, K, x, l in rows:
        if h[N] % 5 == 0: o.write(f'{N} {w} {K} {x // 25} 0\n')
r = subprocess.run([sys.executable, '../exp732_rmt_lower_tail/rmt732.py', '37a', 'cond737.txt'], capture_output=True,
                   text=True, check=True).stdout
print(r.rstrip())
pr = {int(l.split()[0]): float(l.split()[4]) for l in r.splitlines() if l[0] != '#'}
o16 = sh(16)[2] / sh(16)[3]
print(f'P3: model {pr[16]:.4f} observed {o16:.4f} diff {pr[16] - o16:+.4f} ->', 'PASS' if abs(pr[16] - o16) < 0.07 else 'FAIL')
z4, n4 = sh(4)[2] / sh(4)[1], sh(4)[1]; z16, n16 = sh(16)[2] / sh(16)[1], sh(16)[1]
R = z16 / z4; se = R * math.sqrt((1 - z4) / (z4 * n4) + (1 - z16) / (z16 * n16))
print(f'P4: ratio {R:.3f} +- {se:.3f} ->', 'PASS' if R < 1.85 else 'FAIL')
