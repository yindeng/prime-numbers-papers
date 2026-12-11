"""Exp 714 grader: grade714.py out714_fresh.txt out714_l11.txt (predictions in pred714.txt). For l = 11 there are 6 Q (Q = 11 is excluded by the definition Q != l; the first version wrongly required 7)."""
import sys, re
R = {}
for f in sys.argv[1:3]:
    for line in open(f):
        m = re.match(r"l=(\d+) e=([+-]1) Q=(\d+) best (\d+) fits (\d+)/(\d+) \(([\d.]+)\)(?: frozen (\d+) failures (\d+))?", line)
        if m:
            l, e, q, b, fit, tot, sh, fz, fl = m.groups(); R[(f, int(l), int(e), int(q))] = (int(b), int(fit), int(tot), float(sh), None if fl is None else int(fl))
F, E = sys.argv[1], sys.argv[2]
def get(f, l, e): return {k[3]: v for k, v in R.items() if k[0] == f and k[1] == l and k[2] == e}
def res(name, ok, txt): print(f"{name} {txt}: {'PASS' if ok else 'FAIL'}")
# P1
fails = {l: sum(v[4] for v in get(F, l, -1).values()) for l in (17, 19, 29, 31, 37)}
tot = {l: sum(v[2] for v in get(F, l, -1).values()) for l in (17, 19, 29, 31, 37)}
res('P1', all(fails[l] == 0 for l in fails) and all(len(get(F, l, -1)) >= 6 for l in fails), 'l=17,19,29,31,37 e=-1 frozen lambda: ' + ', '.join(f'l={l} {fails[l]} failures in {tot[l]}' for l in fails))
# P2
g = get(F, 23, -1); ok = g[17][4] == 0 and all(g[q][3] < 0.5 for q in (5, 7, 11, 13, 19))
res('P2', ok, f"l=23 e=-1: Q17 failures {g[17][4]}/{g[17][2]}; other Q best shares " + ', '.join(f'Q{q} {g[q][3]:.3f}' for q in (5, 7, 11, 13, 19)))
# P3
mx = {l: max(v[3] for v in get(F, l, -1).values()) for l in (41, 43, 47)}
res('P3', all(x < 0.5 for x in mx.values()), 'l=41,43,47 e=-1 max best share over Q: ' + ', '.join(f'l={l} {x:.3f}' for l, x in mx.items()))
# P4
mx = {l: max(v[3] for v in get(F, l, 1).values()) for l in (17, 19, 23, 29, 31, 37, 41, 43, 47)}
res('P4', all(x < 0.15 for x in mx.values()), 'e=+1 max best share over Q: ' + ', '.join(f'l={l} {x:.3f}' for l, x in mx.items()))
# P5
g = get(E, 11, -1)
res('P5', len(g) == 6 and all(v[1] == v[2] for v in g.values()), 'l=11 e=-1 all n<=2.2e7: ' + ', '.join(f'Q{q} lam {v[0]} {v[1]}/{v[2]}' for q, v in sorted(g.items())))
