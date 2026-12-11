"""Exp 728 grading of out728_37a.txt and out728_66a.txt against pred728.txt."""
import math, sys
from collections import defaultdict
EXP = {'37a': {3: .3349, 5: .1723, 7: .0985}, '66a': {3: .4097, 5: .1715, 7: .1273}}
CL = {'37a': (0, 2, 4), '66a': (1, 3, 5)}
L = (3, 5, 7, 11, 13); p2 = []; p3 = []; p4 = []; p1 = True
for cv in ('37a', '66a'):
    R = [tuple(l.split()) for l in open(f'out728_{cv}.txt') if l[0] != '#']
    stop = [l for l in open(f'out728_{cv}.txt') if 'stop' in l]
    D = defaultdict(list); bad = dev = zero = 0
    for N, w, K, x, d in R:
        N, w, K, x, d = int(N), int(w), int(K), int(x), float(d)
        if d >= 1e-3: dev += 1
        if x == 0: zero += 1; continue
        if cv == '37a':
            T = 2 ** K; m = math.isqrt(x // T) if x % T == 0 else -1
            if m < 0 or m * m * T != x: bad += 1; continue
        else:
            b = math.isqrt(x); e = (K - 1) // 2
            if b * b != x or b % 2 ** e: bad += 1; continue
            m = b >> e
        while m % 2 == 0: m //= 2
        D[K].append(m)
    print(f'{cv}: {len(R)} N ({R[0][0]}..{R[-1][0]}), zeros {zero}, dev>=1e-3 {dev}, integrality failures {bad}', stop)
    p1 = p1 and dev == 0 and bad == 0
    a, b, c = CL[cv]
    print('  counts by K:', {k: len(v) for k, v in sorted(D.items())})
    for l in L:
        s = [sum(m % l == 0 for m in D[k]) / len(D[k]) for k in (a, b, c)]
        print(f'  l={l}: share l | m_odd at K={a},{b},{c}: {s[0]:.4f} {s[1]:.4f} {s[2]:.4f}')
        p2.append(s[0] > s[1])
        if l in EXP[cv]: p4.append(s[0] > EXP[cv][l]); print(f'      vs exploration {EXP[cv][l]:.4f}')
    ml = [sum(math.log2(m) for m in D[k]) / len(D[k]) for k in (a, b, c)]
    print('  mean log2 m_odd:', [round(v, 3) for v in ml]); p3.append(ml[0] > ml[1] > ml[2])
print('P1 integrality', 'PASS' if p1 else 'FAIL')
print(f'P2 {sum(p2)}/10', 'PASS' if sum(p2) >= 9 else 'FAIL')
print(f'P3 {sum(p3)}/2', 'PASS' if all(p3) else 'FAIL')
print(f'P4 {sum(p4)}/6', 'PASS' if sum(p4) >= 4 else 'FAIL')
