"""Grade exp 723. usage: python3 grade723.py out723.txt"""
import sys
L = 19
rows = [l.split() for l in open(sys.argv[1]) if l[0].isdigit()]
R = [(int(r[0]), int(r[1]), int(r[4]), int(r[5]), float(r[6]), r[7]) for r in rows]
p1 = [r for r in R if r[4] >= 1e-4]; p2 = [r for r in R if r[5] == 'none']
fit = sorted(((sum(any((N * a * a - (c1 * b1 + s * c2 * b2) ** 2) % L == 0 for s in (1, -1)) for N, a, b1, b2, _, _ in R), c1, c2)
              for c1 in range(L) for c2 in range(L)), reverse=True)
orbit = {(13, 12), (6, 12), (13, 7), (6, 7)}
top = fit[0]; out = [f for f in fit if (f[1], f[2]) not in orbit]
p3 = (top[1], top[2]) in orbit and top[0] == len(R) and out[0][0] <= 0.75 * len(R)
print(f'graded N: {len(R)} ({R[0][0]} .. {R[-1][0]})')
print('P1 squares:', 'PASS' if not p1 else 'FAIL', len(p1), [r[0] for r in p1][:10])
print('P2 N a^2 = (13 b1 +- 12 b2)^2 mod 19:', 'PASS' if not p2 else 'FAIL', len(p2), [r[0] for r in p2][:10])
print('P3 refit:', 'PASS' if p3 else 'FAIL', 'best', top, 'best outside orbit', out[0], f'({out[0][0] / len(R):.2f})')
print('alpha = 0:', sum(r[1] == 0 for r in R), '; b1 = 0:', sum(r[2] == 0 for r in R), '; b2 = 0:', sum(r[3] == 0 for r in R))
