"""Exp 309: grade pred309.txt.  Reads theory309.txt and run309_1e11.txt.  Usage: python3 grade309.py > grade309_out.txt"""
import math, cmath, re
P = lambda ok: 'PASS' if ok else 'FAIL'
PRED = {}
for l in open('theory309.txt'):
    m = re.match(r'PRED sched=(\w) X=(\d+) mean_re=(\S+) mean_im=(\S+)', l)
    if m: PRED[(m[1], int(m[2]))] = complex(float(m[3]), float(m[4]))
C = {}
for l in open('run309_1e11.txt'):
    if l.startswith('C '):
        t = l.split(); v = list(map(float, t[2:])); x = int(t[1])
        C[x] = {'L': complex(v[0], 0), 'A': complex(v[1], v[2]), 'B': complex(v[3], v[4]), 'C': complex(v[5], v[6]), 'D': complex(v[7], v[8]), 'E': complex(v[9], v[10])}
XS = [10 ** 9, 10 ** 10, 10 ** 11]
fails = 0; print("R1 Selberg-Delange (E, D): mean vs pred")
for s in 'ED':
    for x in XS:
        m = C[x][s] / x; p = PRED[(s, x)]; tol = 0.03 * abs(p) + 3 / math.sqrt(x); bad = abs(m - p) > tol; fails += bad
        print(f"  {s} x={x:.0e}: mean {m:.4e}  pred {p:.4e}  |diff|/|pred| {abs(m - p) / abs(p):.4f}{'  FAIL' if bad else ''}")
print(f"R1 failures {fails} of 6 (<= 1) -> {P(fails <= 1)}")
fails = 0; print("R2 running dial (A, B): q = mean/pred")
for s in 'AB':
    for x in XS:
        q = (C[x][s] / x) / PRED[(s, x)]; bad = not (0.6 <= abs(q) <= 1.5 and abs(cmath.phase(q)) <= 0.4); fails += bad
        print(f"  {s} x={x:.0e}: mean {C[x][s] / x:.4e}  pred {PRED[(s, x)]:.4e}  |q| {abs(q):.3f}  arg q {cmath.phase(q):+.3f}{'  FAIL' if bad else ''}")
print(f"R2 failures {fails} of 6 (<= 1) -> {P(fails <= 1)}")
xs = sorted(C)
def M(s, X): return max(abs(C[x][s]) for x in xs if x <= X)
ok = True; print("R3 envelope decay Q = [M(1e11)/1e11] / [M(1e9)/1e9]  (sqrt x ~ 0.1; log-power main term >= ~0.5)")
for s in 'LCABDE':
    Q = (M(s, 1e11) / 1e11) / (M(s, 1e9) / 1e9); want = Q <= 0.3 if s in 'LC' else Q >= 0.4; ok &= want
    print(f"  {s}: Q = {Q:.3f} ({'<= 0.3' if s in 'LC' else '>= 0.4'}) {'ok' if want else 'OUT'};  |S(1e11)|/sqrt(1e11) = {abs(C[10 ** 11][s]) / math.sqrt(1e11):.2f}")
print(f"R3 -> {P(ok)}")
ok = True; print("R4 |mean_C| <= 0.05 |pred_D|")
for x in XS[1:]:
    a = abs(C[x]['C'] / x); b = 0.05 * abs(PRED[('D', x)]); ok &= a <= b; print(f"  x={x:.0e}: |mean_C| {a:.3e}  0.05|pred_D| {b:.3e}")
print(f"R4 -> {P(ok)}")
