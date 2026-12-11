"""Exp 736 grading of out736.txt, ln736.txt, rmt736.txt against pred736.txt."""
import math
from collections import defaultdict
bad = zeroT1 = n = 0; D = defaultdict(list)
for l in open('out736.txt'):
    if l[0] == '#': continue
    N, w, K, x, d = l.split(); T, x = 2 ** int(K), int(x); n += 1
    q, r = divmod(x, T)
    if float(d) >= 0.01 or r or math.isqrt(q) ** 2 != q: bad += 1
    if T == 1 and x == 0: zeroT1 += 1
    D[T].append(x)
def rd(fn): return {int(t[0]): [float(v) for v in t[1:]] for t in (l.split() for l in open(fn) if l[0] != '#')}
L, R = rd('ln736.txt'), rd('rmt736.txt')
oz = {T: L[T][1] for T in L}; om = {T: L[T][2] for T in L}
print(f'twists {n}; not T*m^2 or dev>=0.01: {bad}; T=1 zeros: {zeroT1}')
for T in sorted(L): print(f'T={T} n={int(L[T][0])} vanish {oz[T]:.4f} mean log2 x {om[T]:.3f}  LN {L[T][3]:.4f}  RMT {R[T][3]:.4f}')
dl, dr = abs(L[16][3] - oz[16]), abs(R[16][3] - oz[16]); ratio = oz[16] / oz[4]
print(f'T=16 |LN-obs| {dl:.4f} |RMT-obs| {dr:.4f}; ratio {ratio:.3f}; mean diff 16-4 {om[16] - om[4]:.3f}')
p = [bad == 0 and zeroT1 == 0, dr < dl, 1.3 <= ratio <= 2.1, om[1] < om[4] < om[16] and 0.4 <= om[16] - om[4] <= 0.9]
for i, v in enumerate(p): print(f'P{i + 1}', 'PASS' if v else 'FAIL')
