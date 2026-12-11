"""Exp 307: grade pred307.txt.  Reads theory307.txt and cut307_X.txt.  Usage: python3 grade307.py > grade307_out.txt"""
import math, re
P = lambda ok: 'PASS' if ok else 'FAIL'
DIAL, PLAT, KC, FY = {}, {}, {}, {}
for l in open('theory307.txt'):
    m = re.match(r'DIAL u=(\S+) g_rev=(\S+) F_fwd_lead=(\S+)', l)
    if m: DIAL[float(m[1])] = (float(m[2]), float(m[3]))
    m = re.match(r'PLATEAU x=(\d+) F_fwd_pred=(\S+)', l)
    if m: PLAT[int(m[1])] = float(m[2])
    m = re.match(r'KCURVE K=(\d+) B=(\S+) D=(\S+)', l)
    if m: KC[int(m[1])] = (float(m[2]), float(m[3]))
    m = re.match(r'FIXEDY y=(\d+) mean_fwd_limit=(\S+)', l)
    if m: FY[int(m[1])] = float(m[2])
XS = [10 ** 9, 10 ** 10, 10 ** 11]
D = {}
for X in XS:
    D[X] = {}
    for l in open(f'cut307_{X}.txt'):
        if l.startswith('T '):
            _, lab, y, f, r = l.split(); D[X][lab] = (int(y), int(f) / X, int(r) / X)
lam = {X: D[X]['all'][1] for X in XS}
fails = 0; print("F1 plateau: F = mean(fwd) log^2 X vs P, tolerance 0.10|P| + 3 log X/sqrt(K)")
for X in XS:
    L = math.log(X)
    for u in (1.5, 1.75):
        y, f, r = D[X][f'u={u:g}']; F = f * L * L; K = X / y; tol = 0.10 * abs(PLAT[X]) + 3 * L / math.sqrt(K); bad = abs(F - PLAT[X]) > tol; fails += bad
        print(f"  X={X:.0e} u={u}: F = {F:+.3f}  P = {PLAT[X]:+.3f}  tol {tol:.3f}{'  FAIL' if bad else ''}")
print(f"F1 failures {fails} of 6 (<= 1) -> {P(fails <= 1)}")
fails = 0; print("F2 top end: mean(fwd) log X vs B(K) + D(K)/log X, tolerance 0.05 + 0.10|pred|")
for X in XS:
    L = math.log(X); row = []
    for K in sorted(KC):
        y, f, r = D[X][f'K={K}']; v = f * L; pr = KC[K][0] + KC[K][1] / L; bad = abs(v - pr) > 0.05 + 0.10 * abs(pr); fails += bad
        row.append(f"K={K}: {v:+.3f} (pred {pr:+.3f}){'!' if bad else ''}")
    print(f"  X={X:.0e}: " + '  '.join(row))
print(f"F2 failures {fails} of 18 (<= 2) -> {P(fails <= 2)}")
fails = 0; print("F3 forward beyond u = 2: F / F_lead")
for X in XS[1:]:
    L = math.log(X); row = []
    for u in (2.5, 3, 4, 5, 6):
        y, f, r = D[X][f'u={u:g}']; F = f * L * L; q = F / DIAL[u][1]; bad = not (0.5 <= q <= 2.0); fails += bad
        row.append(f"u={u:g}: F={F:+.2f} lead={DIAL[u][1]:+.2f} ratio={q:.2f}{'!' if bad else ''}")
    print(f"  X={X:.0e}: " + '  '.join(row))
print(f"F3 failures {fails} of 10 (<= 1) -> {P(fails <= 1)}")
ok = True; print("F4 fixed small y: mean(fwd) vs prod (p-1)/(p+1)")
for X in XS:
    for yy in (10, 100):
        y, f, r = D[X][f'y={yy}']; q = f / FY[yy]; ok &= abs(q - 1) <= 0.05
        print(f"  X={X:.0e} y={yy}: {f:.5f} vs {FY[yy]:.5f} (ratio {q:.4f})")
print(f"F4 -> {P(ok)}")
fails = 0; print("R1 reverse dial: mean(rev) vs g(u), tolerance 1.5/log X")
for X in XS:
    L = math.log(X); row = []
    for u in (1.25, 1.5, 1.75, 2.25, 2.5, 3, 4, 5, 6, 8):
        y, f, r = D[X][f'u={u:g}']; bad = abs(r - DIAL[u][0]) > 1.5 / L; fails += bad
        row.append(f"u={u:g}: {r:+.4f} (g {DIAL[u][0]:+.4f}){'!' if bad else ''}")
    print(f"  X={X:.0e}: " + '  '.join(row))
print(f"R1 failures {fails} of 30 (<= 2) -> {P(fails <= 2)}")
ok = all(abs(D[X][f'u={u}'][2]) <= 0.02 for X in XS for u in (8, 10))
print("R2 |mean(rev)| at u = 8, 10: " + '  '.join(f"X={X:.0e}: {D[X]['u=8'][2]:+.5f}, {D[X]['u=10'][2]:+.5f}" for X in XS) + f" -> {P(ok)}")
X = XS[-1]; ok = True; print(f"C1 coupling at X = 1e11: mean(lambda) = {lam[X]:+.3e}")
for u in (1.25, 1.5, 2.5, 3, 4, 5):
    y, f, r = D[X][f'u={u:g}']; prod = f * r; ok &= abs(lam[X]) <= 0.05 * abs(prod)
    print(f"  u={u:g}: mean(fwd) {f:+.3e} x mean(rev) {r:+.4f} = {prod:+.3e};  ratio mean(lambda)/product = {lam[X]/prod:+.4f}")
print(f"C1 -> {P(ok)}")
