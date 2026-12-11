"""Exp 279: grade P2 of pred279.txt from count279_6_5_run2.txt.  Usage: python3 grade279.py"""
import re
C = {2: 0, 3: -.057, 5: .049, 7: .048, 11: .039, 13: .034}
d, N = {}, None
for line in open('count279_6_5_run2.txt'):
    m = re.match(r'c=\S+ N=(\d+)', line)
    if m: N = int(m[1]); d[N] = {}; continue
    m = re.match(r'\s+p=\s*(\d+) count=\d+ D=(\S+) D/N\^\(c/2\)=(\S+) D/N\^\(1/2\)=(\S+)', line)
    if m: d[N][int(m[1])] = (float(m[3]), float(m[4]))
top = max(d)
for p in C: print(f'p={p:2d}  predicted C_p={C[p]:+.3f}  D/N^0.6 at {top:.0e} = {d[top][p][0]:+.4f}   D/sqrt(N) by checkpoint: ' + ' '.join(f'{d[n][p][1]:+.2f}' for n in sorted(d)))
a = max(abs(d[n][2][1]) for n in d if n >= 10**6)
print(f'P2a: max |D_2|/sqrt(N) (N >= 1e6) = {a:.2f} (<= 3): {"PASS" if a <= 3 else "FAIL"}')
print(f'P2b: D_3 at {top:.0e} = {d[top][3][0]:+.4f} N^0.6 (< 0): {"PASS" if d[top][3][0] < 0 else "FAIL"}')
S = sum(d[top][p][0] for p in (5, 7, 11, 13))
print(f'P2c: S = {S:+.4f} (0.170 +- 0.15, > 0): {"PASS" if abs(S - .170) <= .15 and S > 0 else "FAIL"}')
