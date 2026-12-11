"""Exp 729: central-value statistics of twists by (Tamagawa exponent K, omega). Reads twistfam output files
(N omega K x dev). usage: python3 ana729.py CURVE FILE"""
import sys, math
from collections import defaultdict
from scipy.stats import chi2_contingency
cv, fn = sys.argv[1], sys.argv[2]
D = defaultdict(list)
for l in open(fn):
    if l[0] == '#': continue
    N, w, K, x, d = l.split(); D[(int(K), int(w))].append(int(x))
print('# curve', cv, 'file', fn)
print('# K omega count zeros zero_share mean_log2_x sd_mean')
byK = defaultdict(list)
for k in sorted(D):
    v = D[k]; nz = [math.log2(a) for a in v if a]; byK[k[0]] += v
    if not nz: print(*k, len(v), len(v), '1.0000', 'nan', 'nan'); continue
    m = sum(nz) / len(nz); sd = (sum((y - m) ** 2 for y in nz) / (len(nz) - 1)) ** .5 / len(nz) ** .5 if len(nz) > 1 else 0
    print(*k, len(v), len(v) - len(nz), f'{(len(v)-len(nz))/len(v):.4f}', f'{m:.3f}', f'{sd:.3f}')
print('# pooled by K: K count zero_share mean_log2_x')
for K in sorted(byK):
    v = byK[K]; nz = [math.log2(a) for a in v if a]
    print('K', K, len(v), f'{1 - len(nz)/len(v):.4f}', f'{sum(nz)/len(nz):.3f}')
print('# homogeneity over omega within K (cells with >= 150 N): K cells chi2_p mean_spread')
for K in sorted(byK):
    cells = [w for (k, w) in D if k == K and len(D[(k, w)]) >= 150]
    if len(cells) < 2: continue
    tab = [[sum(1 for a in D[(K, w)] if a == 0), sum(1 for a in D[(K, w)] if a)] for w in cells]
    p = chi2_contingency(tab)[1] if all(r[0] for r in tab) else float('nan')
    ms = [sum(math.log2(a) for a in D[(K, w)] if a) / sum(1 for a in D[(K, w)] if a) for w in cells]
    print('H', K, cells, f'{p:.4f}', f'{max(ms) - min(ms):.3f}')
