"""Exp 731 grading of disc731_37a.txt and disc731_66a.txt against pred731.txt."""
d = {}
for c in ('37a', '66a'):
    for l in open(f'disc731_{c}.txt'):
        if l[0] == '#': continue
        T, n, oz, om, mz, mm = l.split()
        d[c, int(T)] = (int(n), float(oz), float(om), float(mz), float(mm))
for c in ('37a', '66a'):
    for T in (1, 4, 16):
        n, oz, om, mz, mm = d[c, T]
        se = (max(oz, 1e-9) * (1 - oz) / n) ** 0.5
        print(f'{c} T={T:2d} n={n:5d} zero obs {oz:.4f} model {mz:.4f} diff {mz-oz:+.4f} (se {se:.4f})'
              f'  mean log2 x obs {om:.3f} model {mm:.3f} diff {mm-om:+.3f}')
p1 = all(abs(d[c, 16][3] - d[c, 16][1]) <= 0.05 for c in ('37a', '66a'))
p2 = all(abs(d[c, 16][4] - d[c, 16][2]) <= 0.35 for c in ('37a', '66a'))
p3 = all(d[c, 16][4] > d[c, 16][2] for c in ('37a', '66a'))
p4 = all(d[c, 1][1] == 0 and d[c, 1][3] >= 0.02 for c in ('37a', '66a'))
for k, v in zip(('P1', 'P2', 'P3', 'P4'), (p1, p2, p3, p4)): print(k, 'PASS' if v else 'FAIL')
