"""Exp 310: grade pred310.txt.  Usage: python3 grade310.py > grade310_out.txt"""
import math, cmath, re
P = lambda ok: 'PASS' if ok else 'FAIL'
PRED = {}
for l in open('theory310.txt'):
    m = re.match(r'PRED sched=(\w) X=(\d+) mean_re=(\S+) mean_im=(\S+)', l)
    if m: PRED[(m[1], int(m[2]))] = complex(float(m[3]), float(m[4]))
C = {}
for l in open('run310_1e11.txt'):
    if l.startswith('C '):
        t = l.split(); v = list(map(float, t[2:]))
        C[int(t[1])] = {'L': complex(v[0], 0), 'T': complex(v[1], v[2]), 'Q': complex(v[3], v[4]), 'S': complex(v[5], v[6]), 'E': complex(v[7], v[8])}
xs = sorted(C); XS = [10 ** 9, 10 ** 10, 10 ** 11]
def Qr(s):
    M = lambda X: max(abs(C[x][s]) for x in xs if x <= X)
    return (M(1e11) / 1e11) / (M(1e9) / 1e9)
q = {s: Qr(s) for s in 'LTQSE'}
for s in 'LTQSE': print(f"envelope ratio {s}: Qr = {q[s]:.3f};  |S(1e11)|/sqrt(1e11) = {abs(C[10 ** 11][s]) / math.sqrt(1e11):.2f}")
print(f"U1 T (and L) Qr <= 0.3: {q['T']:.3f}, {q['L']:.3f} -> {P(q['T'] <= 0.3 and q['L'] <= 0.3)}")
print(f"U2 Q Qr <= 0.35: {q['Q']:.3f} -> {P(q['Q'] <= 0.35)}{'  (inconclusive band 0.35-0.45)' if 0.35 < q['Q'] <= 0.45 else ''}")
fails = 0
for x in XS:
    r = (C[x]['S'] / x) / PRED[('S', x)]; bad = not (0.7 <= abs(r) <= 1.4 and abs(cmath.phase(r)) <= 0.2); fails += bad
    print(f"  S x={x:.0e}: mean {C[x]['S'] / x:.4e}  pred {PRED[('S', x)]:.4e}  |q| {abs(r):.3f} arg {cmath.phase(r):+.3f}{'  FAIL' if bad else ''}")
print(f"U3 S Qr >= 0.4: {q['S']:.3f}; ratio failures {fails} of 3 (<= 1) -> {P(q['S'] >= 0.4 and fails <= 1)}")
ok = True
for x in XS:
    m = C[x]['E'] / x; p = PRED[('E', x)]; good = abs(m - p) <= 0.03 * abs(p) + 3 / math.sqrt(x); ok &= good
    print(f"  E x={x:.0e}: mean {m:.4e}  pred {p:.4e}  rel {abs(m - p) / abs(p):.4f}")
print(f"U4 -> {P(ok)}")
