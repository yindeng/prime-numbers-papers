"""Grade exp 724. usage: python3 grade724.py out724.txt"""
import sys, math
R = [tuple(map(float, l.split())) for l in open(sys.argv[1]) if l[0].isdigit()]
def Z(rows):
    n = sum(r[2] for r in rows); z = sum(r[3] for r in rows); p = z / n
    return 11 * p, 11 * math.sqrt(p * (1 - p) / n), int(n)
z0 = Z([r for r in R if r[0] == 0]); z2 = Z([r for r in R if r[0] >= 2])
p1 = z0[0] < 1 and z2[0] > 1 and (1 - z0[0]) > 3 * z0[1] and (z2[0] - 1) > 3 * z2[1]
print(f'Z(s=0) = {z0[0]:.3f} +- {z0[1]:.3f} (n {z0[2]}); Z(s>=2) = {z2[0]:.3f} +- {z2[1]:.3f} (n {z2[2]})')
print('P1:', 'PASS' if p1 else 'FAIL')
ok2 = []
for w in (2, 3, 4):
    a = Z([r for r in R if r[0] == 0 and r[1] == w]); b = Z([r for r in R if r[0] >= 2 and r[1] == w])
    ok2.append(b[0] > a[0]); print(f'  omega {w}: Z(s=0) {a[0]:.3f} (n {a[2]}), Z(s>=2) {b[0]:.3f} (n {b[2]})')
print('P2:', 'PASS' if all(ok2) else 'FAIL', f'{sum(ok2)}/3')
print('P3:', 'PASS' if z2[0] - z0[0] >= 0.25 else 'FAIL', f'difference {z2[0] - z0[0]:.3f}')
odd = [r for r in R if r[0] % 2]
print('P4:', 'PASS' if not odd else 'FAIL', f'odd s rows: {len(odd)}')
for s in sorted({r[0] for r in R}):
    x = Z([r for r in R if r[0] == s]); print(f'  s = {int(s)}: Z {x[0]:.3f} +- {x[1]:.3f} (n {x[2]})')
