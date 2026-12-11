"""Exp 202: grade pred202.txt from sym202_out.txt (P1) and ana202.json (P2-P4).  Writes grade202_out.txt."""
import os, sys, json, re
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def log(t=''):
    print(t); out.append(t)

log(provenance_line())
# P1: k = 4 identity and zero orders
sym = open(os.path.join(HERE, 'sym202_out.txt')).read()
k4 = sym.split('== k = 4')[1] if '== k = 4' in sym else ''
p1_ids = re.findall(r'r = (\d): \(I\).*?: (PASS|FAIL);.*?zero order at alpha = r: (\d+) \(Prop\. 3: >= (\d+)\)', k4)
ok1 = len(p1_ids) == 5 and all(st == 'PASS' and int(zo) == int(lb) for _, st, zo, lb in p1_ids)
log('P1 (k = 4: identity (I) for r = 0..4; zero order of P_{r,4} at alpha = r exactly (4-r)^2 + r^2): '
    + ('pass' if ok1 else ('NOT COMPLETED' if not k4 else 'FAIL')) + '  ' + ', '.join(f'r={r}: {st}, order {zo} (>= {lb})' for r, st, zo, lb in p1_ids))
# P2-P4
A = json.load(open(os.path.join(HERE, 'ana202.json')))
log('\nP2 (real z: |(1 - E1) - V*| <= 2 err + 1e-4, theta in {0.55 .. 0.9}):')
ok2 = True
for z in ('0.5', '0.75', '1.25', '1.5'):
    cells = []
    for r in A[z]['rows']:
        if r['theta'] < 0.55: continue
        gap = abs(1 - r['E1'] - r['Vstar']); tol = 2 * r['E1e'] + 1e-4; ok = gap <= tol; ok2 &= ok
        cells.append(f"{r['theta']}: {gap:.2e} <= {tol:.2e} {'ok' if ok else 'FAIL'}")
    log(f'  z = {z}: ' + '; '.join(cells))
log('  -> ' + ('pass' if ok2 else 'FAIL'))
log('\nP3 (integer k: extrapolated E1, E2 within 2 err + 1e-4 of the exact polynomials):')
ok3 = True
for z in ('2', '3'):
    cells = []
    for r in A[z]['rows']:
        g1 = abs(r['E1'] - r['E1_exact']); t1 = 2 * r['E1e'] + 1e-4
        g2 = abs(r['E2'] - r['E2_exact']); t2 = 2 * r['E2e'] + 1e-4
        ok = g1 <= t1 and g2 <= t2; ok3 &= ok
        cells.append(f"{r['theta']}: E1 {g1:.1e}/{t1:.1e}, E2 {g2:.1e}/{t2:.1e} {'ok' if ok else 'FAIL'}")
    log(f'  k = {z}: ' + '; '.join(cells))
log('  -> ' + ('pass' if ok3 else 'FAIL'))
log('\nP4 (log-log slope of E2 vs (2 theta - 1) on [0.55, 0.7] within 0.15 of (z-2)^2 + 3; z = 3: of the exact local slope 3.461):')
ok4 = True
for z in ('0.5', '0.75', '1.25', '1.5', '2', '3'):
    sl = A[z]['slope']; target = 3.461 if z == '3' else (float(z) - 2) ** 2 + 3
    ok = sl is not None and abs(sl - target) <= 0.15; ok4 &= ok
    log(f"  z = {z}: slope {sl:.3f} vs {target:.3f} {'ok' if ok else 'FAIL'}")
log('  -> ' + ('pass' if ok4 else 'FAIL'))
log(f"\nDecision: P1 {'pass' if ok1 else 'fail'}, P2 {'pass' if ok2 else 'fail'} -> "
    + ('"r swaps = r large Thoma coordinates" exact for k <= 4; V* is the first Bonferroni term for all theta; T_2 = E[binom(N, 2)] is the two-swap term for real z (by continuation)'
       if ok1 and ok2 else 'see pred202.txt'))
open(os.path.join(HERE, 'grade202_out.txt'), 'w').write('\n'.join(out) + '\n')
