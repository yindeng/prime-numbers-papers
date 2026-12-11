"""Exp 499: grade pred499.txt (M1-M3, C0-C3) and pred499_addendum.txt (A1-A3)."""
import re, math
def model(path):
    d = {}
    for l in open(path):
        m = re.match(r'L=([\d.]+) R=(\d) c_V=([-\d.]+) kappa=([\d. ]+) P0', l)
        if m: d[(round(float(m[1]), 2), int(m[2]))] = (float(m[3]), [float(x) for x in m[4].split()])
    return d
def census(path):
    l = open(path).read()
    L = float(re.search(r'L=([\d.]+)', l)[1]); cv = re.search(r'c_V=([-\d.]+)\(([\d.]+)\)', l)
    k = re.findall(r'k\d=([\d.]+)\(([\d.]+)\)', l)
    return L, (float(cv[1]), float(cv[2])), [(float(a), float(b)) for a, b in k]
ok = lambda b: 'pass' if b else 'FAIL'
M36 = model('model499_exp36L_out.txt'); M5 = model('model499_exp36L_R5_out.txt'); M497 = model('model499_exp497L_out.txt')
k36 = dict(zip([19.10, 21.40, 23.71, 26.01, 27.16, 29.94, 32.24, 34.54], [0.463, 0.465, 0.465, 0.466, 0.465, 0.466, 0.467, 0.468]))
cv497 = dict(zip([21.11, 23.41, 25.51, 27.65, 29.94, 32.24, 34.54, 36.84, 39.14, 41.45],
                 [-1.9854, -1.9740, -1.9737, -1.9676, -1.9608, -1.9569, -1.9516, -1.9459, -1.9418, -1.9404]))
print('== M1: order-4 kappa_1 vs exp 36 (tol 0.010); order 5 shown for reference')
r = True
for L, d in k36.items():
    m4 = M36[(L, 4)][1][0]; m5 = M5[(L, 5)][1][0]; r &= abs(m4 - d) <= 0.010
    print('L=%.2f data=%.3f R4=%.4f (%+.4f) R5=%.4f (%+.4f)' % (L, d, m4, m4 - d, m5, m5 - d))
print('M1', ok(r))
print('== M2: order-4 c_V vs exp 497 (tol 0.020); order 5 shown for reference')
r = True
for L, d in cv497.items():
    m4 = M497[(L, 4)][0]; m5 = M497[(L, 5)][0]; r &= abs(m4 - d) <= 0.020
    print('L=%.2f data=%.4f R4=%.4f (%+.4f) R5=%.4f (%+.4f)' % (L, d, m4, m4 - d, m5, m5 - d))
print('M2', ok(r))
print('== M3: convergence at L = 29.94')
r = True
for name, f in (('kappa_1', lambda R: M36[(29.94, R)][1][0]), ('c_V', lambda R: M36[(29.94, R)][0])):
    a, b, c = f(2), f(3), f(4); r &= abs(c - b) < abs(b - a)/2
    print('%s R2=%.4f R3=%.4f R4=%.4f R5=%.4f steps %+.4f %+.4f %+.4f' % (name, a, b, c, M5[(29.94, 5)][1][0] if name == 'kappa_1' else M5[(29.94, 5)][0], b - a, c - b,
          (M5[(29.94, 5)][1][0] if name == 'kappa_1' else M5[(29.94, 5)][0]) - c))
print('M3', ok(r))
print('== C0: census at 1e15 vs exp 36 (tol 2.5 sqrt(se^2 + 0.002^2))')
L, cv, k = census('census499_dev_out.txt'); r = True
for j, ref in enumerate([0.468, 0.479, 0.488, 0.493]):
    t = 2.5*math.sqrt(k[j][1]**2 + 0.002**2); r &= abs(k[j][0] - ref) <= t
    print('kappa_%d=%.4f(%.4f) exp36=%.3f diff=%+.4f tol=%.4f' % (j + 1, k[j][0], k[j][1], ref, k[j][0] - ref, t))
print('C0', ok(r))
rows = [('1e15', census('census499_dev_out.txt'))] + [(t, census('census499_%s_out.txt' % t)) for t in ('1e16', '1e17', '1e18')]
print('== C1/C2: fresh windows')
c1 = c2 = True
for t, (L, cv, k) in rows[1:]:
    c1 &= 0.462 <= k[0][0] <= 0.476
    d = [k[j][0] - ref for j, ref in zip((1, 2, 3), (0.479, 0.488, 0.493))]; c2 &= all(abs(x) <= 0.012 for x in d)
    print('%s L=%.3f c_V=%.4f(%.4f) ' % (t, L, *cv) + ' '.join('k%d=%.4f(%.4f)' % (j + 1, *k[j]) for j in range(6)))
print('C1', ok(c1)); print('C2', ok(c2))
xs = [r[1][0] for r in rows]; ys = [r[1][2][0][0] for r in rows]; ws = [1/r[1][2][0][1]**2 for r in rows]
W = sum(ws); xm = sum(w*x for w, x in zip(ws, xs))/W; ym = sum(w*y for w, y in zip(ws, ys))/W
Sxx = sum(w*(x - xm)**2 for w, x in zip(ws, xs)); sl = sum(w*(x - xm)*(y - ym) for w, x, y in zip(ws, xs, ys))/Sxx
print('C3 (exploratory) slope of kappa_1 vs L = %+.5f +- %.5f per unit L' % (sl, 1/math.sqrt(Sxx)))
print('== Addendum A1-A3 (order-5 model, 1e17 and 1e18)')
pred = {'1e17': (-1.9428, [0.4716, 0.4757, 0.4944, 0.4962]), '1e18': (-1.9396, [0.4719, 0.4778, 0.4947, 0.4962])}
a1 = a2 = a3 = True
for t, (L, cv, k) in rows[2:]:
    pc, pk = pred[t]; d = [k[j][0] - pk[j] for j in range(4)]
    a1 &= abs(d[0]) <= 0.008 and all(abs(x) <= 0.010 for x in d[1:]); a2 &= abs(cv[0] - pc) <= 0.005; a3 &= d[0] < 0
    print('%s c_V diff %+.4f; kappa diffs %s' % (t, cv[0] - pc, ' '.join('%+.4f' % x for x in d)))
print('A1', ok(a1)); print('A2', ok(a2)); print('A3', ok(a3))
