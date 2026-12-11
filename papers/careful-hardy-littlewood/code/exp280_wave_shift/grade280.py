"""Exp 280: grade pred280.txt from design280_1e10.txt and count280_1e10.txt.  Usage: python3 grade280.py"""
import re
def load(f):
    out = {}
    for line in open(f):
        if line.startswith('#'): continue
        d = dict(re.findall(r'(\w+)=([^ ]+)', line)); out[(line.split()[0], int(d['dec'][2:]))] = d
    return out
C = load('count280_1e10.txt')
ok = lambda b: 'PASS' if b else 'FAIL'
chi = lambda d, l: float(d[f'chi{l}'].split('/')[0])
print('Stage 1 (residue tables):')
A8, A9 = C[('A', 8)], C[('A', 9)]
print(f"  P1: A chi71 = {chi(A8,71):.0f} (900..4000), {chi(A9,71):.0f} (<1300); chi5 = {chi(A8,5):.1f}, {chi(A9,5):.1f} (<32): "
      + ok(900 <= chi(A8, 71) <= 4000 and chi(A9, 71) < 1300 and chi(A8, 5) < 32 and chi(A9, 5) < 32))
p2 = all(chi(C[(s, d)], 3) < 10 and chi(C[(s, d)], 7) < 53 for s in 'AB' for d in (8, 9)) and all(chi(C[('B', d)], 5) < 32 and chi(C[('B', d)], 71) < 762 for d in (8, 9))
print('  P2: chi3 ' + ' '.join(f"{chi(C[(s,d)],3):.1f}" for s in 'AB' for d in (8, 9)) + '; chi7 ' + ' '.join(f"{chi(C[(s,d)],7):.1f}" for s in 'AB' for d in (8, 9))
      + f"; B chi5 {chi(C[('B',8)],5):.1f} {chi(C[('B',9)],5):.1f}; B chi71 {chi(C[('B',8)],71):.0f} {chi(C[('B',9)],71):.0f}: " + ok(p2))
print('Stage 2 (prime counts), decades 1e5..1e9:')
for s in 'AB':
    zc, zp = [], []
    for d in range(5, 10):
        x = C[(s, d)]; o, p, c = float(x['obs']), float(x['plain']), float(x['cond'])
        zc.append((o - c) / float(x['vcond']) ** .5); zp.append((o - p) / float(x['vplain']) ** .5)
        print(f"  {s} 1e{d}: obs={o:.0f} plain={p:.1f} cond={c:.1f}  obs/plain-1={100*(o/p-1):+.4f}%  z_plain={zp[-1]:+.2f}  z_cond={zc[-1]:+.2f}")
    print(f"  {s}: P3 max|z_cond|={max(map(abs, zc)):.2f}, sum z_cond^2={sum(z*z for z in zc):.1f}: {ok(max(map(abs, zc)) <= 3 and sum(z*z for z in zc) < 20)};"
          f"  P4 max|z_plain|={max(map(abs, zp)):.2f}: {ok(max(map(abs, zp)) <= 3)}")
