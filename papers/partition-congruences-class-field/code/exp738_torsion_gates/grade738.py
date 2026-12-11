"""Exp 738: grade pred738.txt from out738_{14a,26b}.txt and h738_{14a,26b}.txt. usage: python3 grade738.py > grade738.txt"""
from collections import Counter
def load(c):
    h = dict(tuple(map(int, l.split())) for l in open(f'h738_{c}.txt'))
    R = []
    for l in open(f'out738_{c}.txt'):
        if l[0] == '#': continue
        N, w, c2, x, d = l.split(); R.append((int(N), int(c2), int(x), h[int(N)], float(d)))
    return R
def pf(b): return 'PASS' if b else 'FAIL'
A = load('14a'); print('14a twists', len(A), 'max dev', max(r[4] for r in A))
a = [r for r in A if r[1] == 1]; b = [r for r in A if r[1] == -1]
e1 = [r for r in a if (r[2] + r[3] ** 2) % 3]
print(f'P1: class chi(2)=+1: {len(a)} twists, exceptions {len(e1)}; vanishing {sum(r[2] == 0 for r in a)}, '
      f'of which 3 | h {sum(r[2] == 0 and r[3] % 3 == 0 for r in a)} ->', pf(not e1))
e2 = [r for r in b if r[2] % 9]; z = [r for r in b if r[2] == 0]; z3 = [r for r in z if r[3] % 3]
print(f'P2: class chi(2)=-1: {len(b)} twists, 9 not | x {len(e2)}; vanishing {len(z)}, with 3 not | h {len(z3)} '
      f'({len(z3) / len(z):.3f}) ->', pf(not e2 and len(z3) >= 0.25 * len(z)))
B = load('26b'); print('26b twists', len(B), 'max dev', max(r[4] for r in B))
p = [r for r in B if r[1] == -1]; q = [r for r in B if r[1] == 1]
e3 = [r for r in p if (r[2] % 7 == 0) != (r[3] % 7 == 0)]
ratio = Counter(r[2] * pow(r[3] * r[3], -1, 7) % 7 for r in p if r[3] % 7)
print(f'P3: class chi(2)=-1: {len(p)} twists, 7|x vs 7|h mismatches {len(e3)}; x/h^2 mod 7 values {dict(ratio)}; '
      f'vanishing {sum(r[2] == 0 for r in p)} ->', pf(not e3 and len(ratio) == 1))
e4 = [r for r in q if r[2] % 7]
print(f'P4: class chi(2)=+1: {len(q)} twists, 7 not | x {len(e4)}; vanishing {sum(r[2] == 0 for r in q)}, '
      f'with 7 not | h {sum(r[2] == 0 and r[3] % 7 != 0 for r in q)} ->', pf(not e4))
