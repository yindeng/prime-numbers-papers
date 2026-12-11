"""Exp 739 post hoc (not registered): ungated vanishing ratio rank 1 / rank 0 by N half, both curves, plus exp 738's
range (ranks recomputed here with rank739.lrank). usage: PYTHONPATH=../../lib python3 posthoc739.py > posthoc739.txt"""
import math
from rank739 import lrank
def rows(out, h, rk=None, l=None):
    H = dict(tuple(map(int, s.split())) for s in open(h))
    R = dict(tuple(map(int, s.split())) for s in open(rk)) if rk else None
    for s in open(out):
        if s[0] == '#': continue
        t = s.split(); N, c2, x = int(t[0]), int(t[2]), int(t[3])
        yield N, c2, x, (R[N] if R else lrank(N, H[N], l))
def ratio(S):
    a = [x == 0 for N, c, x, r in S if r == 1]; b = [x == 0 for N, c, x, r in S if r == 0]
    pa, pb = sum(a) / len(a), sum(b) / len(b); R = pa / pb
    return f'{pb:.4f} ({len(b)}) -> {pa:.4f} ({len(a)}), ratio {R:.2f} +- {R * math.sqrt((1 - pa) / sum(a) + (1 - pb) / sum(b)):.2f}'
for c, l, ung in (('14a', 3, -1), ('26b', 7, 1)):
    old = [r for r in rows(f'../exp738_torsion_gates/out738_{c}.txt', f'../exp738_torsion_gates/h738_{c}.txt', l=l) if r[1] == ung]
    new = [r for r in rows(f'out739_{c}.txt', f'h739_{c}.txt', f'out739_{c}.txt.rank{l}') if r[1] == ung]
    mid = sorted(r[0] for r in new)[len(new) // 2]
    print(c, 'ungated, exp 738 range:', ratio(old))
    print(c, 'ungated, fresh lower half:', ratio([r for r in new if r[0] <= mid]))
    print(c, 'ungated, fresh upper half:', ratio([r for r in new if r[0] > mid]))
