"""Exp 732 grading of rmt732_*.txt and ln732_*.txt against pred732.txt."""
def rd(fn):
    d, N = {}, None
    for l in open(fn):
        if l.startswith('# fit') and ' N ' in l: N = int(l.split()[7])
        if l[0] == '#': continue
        T, n, oz, om, mz, mm = l.split(); d[int(T)] = (int(n), float(oz), float(om), float(mz), float(mm))
    return d, N
R = {c: rd(f'rmt732_{c}.txt') for c in ('37a', '66a')}; L = {c: rd(f'ln732_{c}.txt')[0] for c in ('37a', '66a')}
res = {k: [] for k in ('P1', 'P2', 'P3', 'P4')}
for c in ('37a', '66a'):
    (r, N), l = R[c], L[c]; n, oz, om, mz, mm = r[16]; se = (oz * (1 - oz) / n) ** 0.5
    dr, dl, dm = mz - oz, l[16][3] - oz, mm - om
    print(f'{c}: N {N}; T=16 n {n} obs vanish {oz:.4f} (se {se:.4f}) RMT {mz:.4f} ({dr:+.4f}) LN {l[16][3]:.4f} ({dl:+.4f});'
          f' mean log2 x obs {om:.3f} RMT {mm:.3f} ({dm:+.3f}) LN {l[16][4]:.3f}')
    res['P1'].append(abs(dr) <= 0.03); res['P2'].append(abs(dr) < abs(dl)); res['P3'].append(abs(dm) <= 0.25)
    res['P4'].append(N >= 6)
for k, v in res.items(): print(k, '37a', 'pass' if v[0] else 'fail', '66a', 'pass' if v[1] else 'fail', '->', 'PASS' if all(v) else 'FAIL')
