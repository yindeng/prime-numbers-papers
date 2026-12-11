"""Grade exp 722. usage: python3 grade722.py out722.txt"""
import sys
rows = [l.split() for l in open(sys.argv[1]) if l[0].isdigit()]
p1 = [r for r in rows if float(r[4]) >= 1e-4]
p2 = [r for r in rows if r[6] != r[7]]
z = [r for r in rows if float(r[2]) < 1e-4 and r[3] == '0']
p3a = [r for r in z if r[1] != '0']
p3b = [r for r in rows if r[1] == '0' and int(r[3]) % 11 != 0]
eps = [r for r in rows if r[5] != 'True']
print(f'graded N: {len(rows)} (from {rows[0][0]} to {rows[-1][0]}); root-number check not stable: {len(eps)} {[r[0] for r in eps]}')
print('P1 squares:', 'PASS' if not p1 else 'FAIL', f'failures {len(p1)}', [r[0] for r in p1][:20])
print('P2 N*alpha^2 = b^2 mod 11:', 'PASS' if not p2 else 'FAIL', f'failures {len(p2)}', [r[0] for r in p2][:20])
print('P3 zeros:', 'PASS' if not (p3a or p3b) else 'FAIL', f'L = 0 cases {len(z)}, of them alpha != 0: {len(p3a)}; alpha = 0 with 11 not dividing b: {len(p3b)}')
print('alpha = 0 count', sum(r[1] == '0' for r in rows), '; b = 0 count', len(z), '; 11 | b > 0 count', sum(int(r[3]) > 0 and int(r[3]) % 11 == 0 for r in rows))
