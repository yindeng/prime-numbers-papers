"""exp255: grade the registered predictions (pred255.txt) on tables255.txt."""
import sys
from ana255 import load, analyse, decompose
T = load(sys.argv[1] if len(sys.argv) > 1 else 'tables255.txt')
Q = [3, 4, 5, 7, 8, 9, 11, 12, 15, 24]
H = [1e10, 3e10, 1e11, 3e11, 1e12]
ODD = {3, 5, 7, 9, 11, 12, 15, 24}
fails = []
def check(name, ok, msg):
    if not ok: fails.append(f"{name}: {msg}")
for x in H:
    if not any(k[0] == x for k in T):
        fails.append(f"MISSING: no data at registered height {x:.0e} (grading incomplete)"); continue
    for q in Q:
        tab = T[(x, q)]; P1, P2, SW, ID = analyse(tab, q); dec = decompose(tab, q)
        se = {r['a']: abs(r['d']/r['z']) if r['z'] else 0 for r in P1}
        for r in P1:
            check('P1', abs(r['z']) <= 4, f"x={x:.0e} q={q} a={r['a']} z={r['z']:.2f}")
            if x >= 1e11: check('P1abs', abs(r['d']) <= 0.01, f"x={x:.0e} q={q} a={r['a']} d={r['d']:.4f}")
        cd = max(abs(r['classdiff']) for r in P1)
        if q in ODD:
            check('P1c', cd >= 0.5, f"x={x:.0e} q={q} classdiff={cd:.3f}")
            for r in P1:
                if abs(r['classdiff']) >= 0.5: check('P1c-naive', abs(r['znaive']) >= 20, f"x={x:.0e} q={q} a={r['a']} z={r['znaive']:.1f}")
        if q in (4, 8): check('P1c-4,8', cd <= 0.05, f"x={x:.0e} q={q} classdiff={cd:.4f}")
        for r in P2:
            check('P2a', abs(r['zl']) <= 4.5, f"x={x:.0e} q={q} {r['ab']} zl={r['zl']:.2f}")
            if 0.5*(r['N1']+r['N2']) >= 1e7: check('P2b', abs(r['rel']) <= 2e-3, f"x={x:.0e} q={q} {r['ab']} rel={r['rel']:.2e}")
        if P2:
            chi = sum(r['zl']**2 for r in P2); check('P2a-chi2', chi <= 2*len(P2), f"x={x:.0e} q={q} chi2={chi:.1f}/{len(P2)}")
        if q in ODD - {3}:
            sw = max(abs(r['rel']) for r in SW); check('P2c', sw >= 0.10, f"x={x:.0e} q={q} swap={sw:.3f}")
        for a, l, rr in ID: check('P3a', l == rr, f"x={x:.0e} q={q} a={a} {l} vs {rr}")
        if q in (3, 4):
            for a, d, c, ln in dec: check('P3b', abs(c) <= 0.5*se[a], f"x={x:.0e} q={q} a={a} count={c:.2e} se={se[a]:.2e}")
        z1 = max(abs(r['z']) for r in P1); d1 = max(abs(r['d']) for r in P1)
        zl = max((abs(r['zl']) for r in P2), default=0); chi = sum(r['zl']**2 for r in P2)
        cnt = max(abs(c)/se[a] for a, d, c, ln in dec)
        sw = max((abs(r['rel']) for r in SW), default=0)
        print(f"x={x:.0e} q={q:2d}  P1 max|d|={d1:.5f} max|z|={z1:.2f}  classdiff={cd:.3f}  "
              f"P2 len max|z|={zl:.2f} chi2={chi:.1f}/{len(P2)}  swap={sw:.3f}  count/SE max={cnt:.2f}")
print("\nFAILURES:" if fails else "\nALL REGISTERED PREDICTIONS PASS")
for f in fails: print(" ", f)
