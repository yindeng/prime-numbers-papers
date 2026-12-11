"""Exp 504: grade pred504.txt (P1-P4) from census504_2e1{6,7,8}_out.txt and devcensus504_out.txt."""
import re, math
def parse(line):
    L = float(re.search(r'L=([\d.]+)', line)[1])
    e = {int(k): (float(v), float(s)) for k, v, s in re.findall(r'e(\d)=([\d.]+)\(([\d.]+)\)', line)}
    return L, e
dev = [parse(l) for l in open('devcensus504_out.txt') if l.startswith('A=')]
pred = {'2e16': (1.9452, 2.2379, 2.3054), '2e17': (1.9418, 2.2427, 2.3209), '2e18': (1.9387, 2.2470, 2.3350)}
fresh = {t: parse([l for l in open('census504_%s_out.txt' % t) if l.startswith('A=')][0]) for t in pred}
ok = lambda b: 'pass' if b else 'FAIL'
p1 = p2 = True
for t, (L, e) in fresh.items():
    m2, m3, m4 = pred[t]
    d = {2: e[2][0] - m2, 3: e[3][0] - m3, 4: e[4][0] - m4}
    t3 = max(2.5*e[3][1], 0.006); t4 = max(2.5*e[4][1], 0.008); t2 = max(2.5*e[2][1], 0.004)
    p1 &= abs(d[3]) <= t3 and abs(d[4]) <= t4; p2 &= abs(d[2]) <= t2
    print('%s L=%.3f e2=%.4f(%.4f) d=%+.4f tol %.4f | e3=%.4f(%.4f) d=%+.4f tol %.4f | e4=%.4f(%.4f) d=%+.4f tol %.4f' % (
        t, L, *e[2], d[2], t2, *e[3], d[3], t3, *e[4], d[4], t4))
print('P1', ok(p1)); print('P2', ok(p2))
L15, e15 = dev[-1]; L18, e18 = fresh['2e18']; p3 = True
for k in (3, 4):
    diff = e18[k][0] - e15[k][0]; se = math.hypot(e18[k][1], e15[k][1]); p3 &= diff > 2*se
    print('P3 e%d(2e18) - e%d(1e15) = %+.4f, 2 se = %.4f' % (k, k, diff, 2*se))
print('P3', ok(p3))
pts = [(L, e[4]) for L, e in dev if L >= 25]
w = [1/s**2 for _, (v, s) in pts]; c = sum(wi*v for wi, (_, (v, s)) in zip(w, pts))/sum(w)
p4 = all(abs(e[4][0] - c) > 3*e[4][1] for L, e in fresh.values())
print('P4 constant fit to dev e4 (L>=25) = %.4f; fresh misses: %s' % (c, ' '.join('%+.4f' % (e[4][0] - c) for L, e in fresh.values())))
print('P4', ok(p4))
