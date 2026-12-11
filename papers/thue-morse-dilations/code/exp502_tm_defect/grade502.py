"""Exp 502 grader (pred502.txt): python3 grade502.py > grade502_out.txt"""
R = {}
for l in open('def502_out.txt'):
    if l.startswith('DEF'):
        f = dict(t.split('=', 1) for t in l.split()[1:] if '=' in t)
        R[int(f['a'])] = f
P = {2 ** k + s for k in range(1, 13) for s in (-1, 1)}
E = {}
for l in open('../exp498_tm_krylov_all/kry498_out.txt'):
    if l.startswith('KRY'):
        f = dict(t.split('=', 1) for t in l.split()[1:] if '=' in t)
        E[int(f['a'])] = int(f['d'])
print('a computed: %d; all four reconstructions agree: %d of %d' % (len(R), sum(R[a]['consistent'] == 'True' for a in R), len(R)))
exc = [a for a in sorted(R) if int(R[a]['D']) > 0 and a not in P]
print('defect a (not 2^k +- 1): %s' % ' '.join('%d[%s,D=%s,eig1_mult=%s]' % (a, R[a]['bin'], R[a]['D'], R[a].get('eig1_mult')) for a in exc))
print('E1: all multiples of 3: %s' % all(a % 3 == 0 for a in exc))
hi = [a for a in exc if a > 1001]
print('E2: %d defect a in (1001, 2001] >= 6: %s' % (len(hi), len(hi) >= 6))
print('E3: D <= 1 for all non-2^k+-1 a: %s' % all(int(R[a]['D']) <= 1 for a in R if a not in P))
mism = [a for a in E if a in R and int(R[a]['d']) != E[a]]
print('E4: d agrees with exp 498 for all %d a <= 1001: %s %s' % (len(E), not mism, mism))
print('EXPLORE eigenvalue-1 multiplicity on S among defect a: %s' % sorted(set(R[a].get('eig1_mult') for a in exc)))
