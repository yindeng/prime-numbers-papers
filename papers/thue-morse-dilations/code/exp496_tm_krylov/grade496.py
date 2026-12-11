"""Exp 496 grader (pred496.txt): python3 grade496.py > grade496_out.txt"""
import re
import numpy as np

L3 = np.log2(3)
K = {}
for l in open('kry496_out.txt'):
    if l.startswith('KRY'):
        f = dict(t.split('=') for t in l.split()[1:9])
        K[int(f['a'])] = (int(f['k']), int(f['dim']), f['consistent'] == 'True', float(f['k*eff*']))
S = {}
for l in open('../exp494_tm_powers_of_two/stab494_out.txt'):
    m = re.match(r'STAB k=(\d+) a=(\d+) k\*eff\(L=200k,400k,800k,1600k\)= ([\d. ]+) spread', l)
    if m: S[int(m.group(2))] = float(m.group(3).split()[-1])
print('consistency (both projections, both primes): %s' % all(v[2] for v in K.values()))
k1 = all(d <= 2 * k + 2 for k, d, _, _ in K.values())
print('K1: dim <= 2k+2 for all %d a: %s (dims: %s)' % (len(K), k1, ' '.join('%d:%d' % (a, K[a][1]) for a in sorted(K))))
d2 = {a: K[a][3] - S[a] for a in sorted(S)}
print('K2: k*eff* - k*eff_494(L=1600k): ' + ' '.join('%d:%+.4f' % x for x in d2.items()) + ' -> all < 0.01: %s' % all(abs(x) < 0.01 for x in d2.values()))
kmax = max(v[0] for v in K.values()); top = [K[2 ** kmax + s][3] for s in (-1, 1)]
print('K3: k = %d: k*eff* = %.5f (2^k-1), %.5f (2^k+1); in (1.54, 1.585): %s' % (kmax, top[0], top[1], all(1.54 < x < L3 for x in top)))
pts = [(v[0], v[3]) for v in K.values() if v[0] >= 12]
ks = np.array([p[0] for p in pts], float); y = np.array([p[1] for p in pts])
B, A = np.polyfit(-1 / ks, y, 1)
print('K4: fit k*eff* = A - B/k over k >= 12 (pooled, %d points): A = %.5f, B = %.4f, |A - log2 3| = %.5f < 0.01: %s' % (len(ks), A, B, abs(A - L3), abs(A - L3) < 0.01))
