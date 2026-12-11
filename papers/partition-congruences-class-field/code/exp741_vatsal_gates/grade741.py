"""Exp 741: grade pred741.txt from out741_{35,38}.txt and h741_{35,38}.txt. usage: python3 grade741.py > grade741.txt"""
from collections import Counter
def load(c):
    h = dict(tuple(map(int, s.split())) for s in open(f'h741_{c}.txt'))
    R = []
    for s in open(f'out741_{c}.txt'):
        if s[0] == '#': continue
        N, w, k, x, d = s.split(); R.append((int(N), k, int(x), float(d), h[int(N)]))
    return R
def pf(b): return 'PASS' if b else 'FAIL'
for c, l, pu, pg in (('35', 3, 'P1', 'P2'), ('38', 5, 'P3', 'P4')):
    R = load(c)
    print(f'curve {c} (l = {l}): {len(R)} twists, max dev {max(r[3] for r in R):.1e}, classes', dict(Counter(r[1] for r in R)))
    U = [r for r in R if r[1] == 'u']; bad = [r[0] for r in U if r[2] % l]
    print(f'{pu}: class u, l | x: {len(U) - len(bad)}/{len(U)}; exceptions {bad[:10]} ->', pf(not bad))
    G = [r for r in R if r[1] == 'g']; C = Counter()
    for N, k, x, d, h in G:
        u2 = pow(3, -2, l) if N == 3 else h * h % l
        C['zero' if u2 == 0 and x % l == 0 else 'h0x' if u2 == 0 else x * pow(u2, -1, l) % l] += 1
    cs = [k for k in C if k not in ('zero',)]
    ok = len(cs) == 1 and cs[0] not in ('h0x', 0)
    print(f'{pg}: class g, x / u(N)^2 mod {l}:', dict(C), '->', pf(ok))
    print(f'  vanishing x = 0: class u {sum(r[2] == 0 for r in U)}/{len(U)}, class g {sum(r[2] == 0 for r in G)}/{len(G)}')
