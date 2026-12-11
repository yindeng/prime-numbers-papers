"""Exp 494 grader (pred494.txt): python3 grade494.py > grade494_out.txt"""
import re
import numpy as np

L2_3 = np.log2(3)
R = {}
for l in open('rate494_out.txt'):
    if l.startswith('RATE'):
        f = dict(t.split('=') for t in l.split()[1:]); R[int(f['a'])] = (int(f['k']), float(f['eff']))
E370 = {}
for l in open('../exp370_tm_dilations/posthoc370_out.txt'):
    m = re.match(r'a=(\d+) .*eff=([-\d.]+)', l)
    if m: E370[int(m.group(1))] = float(m.group(2))
for l in open('../exp370_tm_dilations/theory370_out.txt'):
    m = re.match(r'RATE a=(\d+) .*eff=([-\d.]+)', l)
    if m: E370.setdefault(int(m.group(1)), float(m.group(2)))
fam = {s: [(k, k * R[2 ** k + s][1]) for k in range(3, 17)] for s in (-1, 1)}
for s in (-1, 1):
    print('2^k%s1: k*eff ' % ('+' if s > 0 else '-') + ' '.join('%d:%.4f' % kv for kv in fam[s]))
r1 = all(abs(fam[s][-1][1] - L2_3) < 0.05 for s in (-1, 1))
print('R1: k*eff at k=16: %.4f, %.4f vs log2 3 = %.4f (within 0.05): %s' % (fam[-1][-1][1], fam[1][-1][1], L2_3, r1))
drops = [(s, k2, x1 - x2) for s in (-1, 1) for (k1, x1), (k2, x2) in zip(fam[s][3:], fam[s][4:]) if x2 < x1 - 0.01]
print('R2: non-decreasing k = 6..16 within 0.01: %s %s' % (not drops, drops))
d3 = max(abs(fam[1][i][1] / fam[-1][i][1] - 1) for i in range(7, 14))
print('R3: max relative family difference k >= 10: %.4f < 0.02: %s' % (d3, d3 < 0.02))
d4 = [(a, R[a][1] - E370[a]) for a in sorted(R) if a in E370]
print('R4: new minus exp 370 eff: ' + ' '.join('%d:%+.4f' % x for x in d4) + ' -> within 0.003: %s' % all(abs(x) < 0.003 for _, x in d4))
# post hoc: fit k*eff = A - B/k on the family mean, k = 8..16
ks = np.arange(8, 17); y = np.array([(fam[-1][k - 3][1] + fam[1][k - 3][1]) / 2 for k in ks])
B, A = np.polyfit(-1.0 / ks, y, 1)
print('post hoc fit (family mean, k = 8..16): k*eff = %.4f - %.3f/k ; A - log2 3 = %+.4f' % (A, B, A - L2_3))
for k0 in (8, 10, 12):
    kk = ks[ks >= k0]; yy = y[ks >= k0]; b, a_ = np.polyfit(-1.0 / kk, yy, 1)
    print('  from k >= %d: A = %.4f' % (k0, a_))
