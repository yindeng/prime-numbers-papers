"""Exp 738 post hoc (not registered): in each class, the share with l | h and the vanishing share split by l | h;
in the ungated classes, x / (l-part forced by Tamagawa) mod l against h mod l. usage: python3 posthoc738.py > posthoc738.txt"""
from collections import Counter
for c, l, f in (('14a', 3, 9), ('26b', 7, 7)):
    h = dict(tuple(map(int, s.split())) for s in open(f'h738_{c}.txt'))
    R = [tuple(map(int, s.split()[:4])) for s in open(f'out738_{c}.txt') if s[0] != '#']
    for c2 in (1, -1):
        S = [r for r in R if r[2] == c2]
        for d in (True, False):
            T = [r for r in S if (h[r[0]] % l == 0) == d]
            print(f'{c} chi(2)={c2:+d} {l}|h={d}: twists {len(T)} ({len(T) / len(S):.3f}), vanishing {sum(r[3] == 0 for r in T) / len(T):.4f}')
        C = Counter((r[3] // f % l, h[r[0]] % l) for r in S if r[3])
        print(f'  (x/{f} mod {l}, h mod {l}) for nonzero x:', dict(sorted(C.items())))
