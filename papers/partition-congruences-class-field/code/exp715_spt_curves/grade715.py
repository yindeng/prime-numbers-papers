"""Exp 715 grader: grade715.py out715_P1.txt out715_new.txt (predictions in pred715.txt)."""
import sys, re
def load(f):
    R = {}
    for line in open(f):
        m = re.match(r"l=(\d+) Q=(\d+) N (\d+) best (-?\d+) fits (\d+) \(([\d.]+)\)(?: curve (\d+) failures (\d+))?", line)
        if m:
            l, q, N, b, fit, sh, cl, cf = m.groups(); R[(int(l), int(q))] = (int(N), int(b), float(sh), None if cf is None else int(cf))
    return R
A, B = load(sys.argv[1]), load(sys.argv[2])
def out(n, ok, t): print(f"{n} {t}: {'PASS' if ok else 'FAIL'}")
L1 = (11, 17, 19, 29, 31, 37)
fl = {l: sum(v[3] for (k, q), v in A.items() if k == l) for l in L1}; nn = {l: sum(v[0] for (k, q), v in A.items() if k == l) for l in L1}
nq = {l: sum(1 for (k, q) in A if k == l) for l in L1}
out('P1', all(fl[l] == 0 for l in L1) and all(nq[l] >= 150 for l in L1), 'Q in [29, 1000]: ' + ', '.join(f'l={l} {fl[l]} failures / {nn[l]} N over {nq[l]} Q' for l in L1))
Qs = (5, 7, 11, 13, 17, 19, 23)
mn = {l: min(B[(l, q)][2] for q in Qs if (l, q) in B) for l in (53, 59, 67)}
out('P2', all(x < 0.5 for x in mn.values()), 'l=53,59,67 min over Q of best share: ' + ', '.join(f'l={l} {x:.3f}' for l, x in mn.items()))
ok3 = True; t3 = []
for l in (61, 71, 73):
    row = [B[(l, q)] for q in Qs]; good = [v[2] < 0.5 or v[3] == 0 for v in row]; ok3 &= all(good)
    t3.append(f"l={l} " + ' '.join(f"Q{q}:{v[2]:.3f}/cf{v[3]}" for q, v in zip(Qs, row)))
out('P3', ok3, '; '.join(t3))
r4 = {l: min(1 - B[(l, q)][3] / B[(l, q)][0] for q in Qs) for l in (41, 43)}
out('P4', all(x < 0.5 for x in r4.values()), 'l=41,43 min over Q of curve-lambda fit share: ' + ', '.join(f'l={l} {x:.3f}' for l, x in r4.items()))
