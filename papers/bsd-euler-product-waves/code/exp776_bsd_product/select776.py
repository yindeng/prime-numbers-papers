"""Exp 776: enumerate elliptic curves with small Weierstrass coefficients, one per isogeny class (key: conductor and
a_p for p < 300), conductor <= 2e5, analytic rank by PARI; select 12 classes per rank 0..3 by a fixed rule, plus
234446a1 (rank 4, exp 620).  Rule: for rank r, 12 bins equally spaced in log N between the smallest conductor of rank r
found and 2e5; in each bin take the class whose log N is closest to the bin centre (ties: lexicographically smallest
a-invariants of the minimal model).  Output: curves776.txt (label-free: N, rank, minimal ainvs, short-model A B)."""
import cypari2, math, sys
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
NMAX = 200000
PR = [int(p) for p in pari.primes(62)]  # primes < 300
classes = {}
for a1 in (0, 1):
    for a2 in (-1, 0, 1):
        for a3 in (0, 1):
            for a4 in range(-40, 41):
                for a6 in range(-40, 41):
                    ai = [a1, a2, a3, a4, a6]
                    try:
                        E = pari.ellinit(ai)
                        if pari.length(E) == 0: continue
                    except Exception:
                        continue
                    if E.disc() == 0: continue
                    Em = pari.ellminimalmodel(E)
                    N = int(pari.ellglobalred(Em)[0])
                    if N > NMAX: continue
                    key = (N,) + tuple(int(pari.ellap(Em, p)) for p in PR)
                    ain = [int(c) for c in Em[:5]]
                    if key not in classes or ain < classes[key]: classes[key] = ain
print("# classes", len(classes), file=sys.stderr)
rows = []
for key, ain in classes.items():
    E = pari.ellinit(ain); r = int(pari.ellanalyticrank(E)[0])
    rows.append((key[0], r, ain))
rows.sort()
with open("classes776.txt", "w") as f:
    for N, r, ain in rows: f.write(f"{N} {r} {' '.join(map(str, ain))}\n")
sel = []
for r in range(4):
    cand = [(N, ain) for N, rr, ain in rows if rr == r]
    lo, hi = math.log(min(N for N, _ in cand)), math.log(NMAX)
    for b in range(12):
        a, c = lo + (hi - lo) * b / 12, lo + (hi - lo) * (b + 1) / 12
        inb = [(abs(math.log(N) - (a + c) / 2), ain, N) for N, ain in cand if a <= math.log(N) <= c]
        if not inb: continue
        d, ain, N = min(inb); sel.append((r, N, ain))
sel.append((4, 234446, [1, -1, 0, -79, 289]))
with open("curves776.txt", "w") as f:
    f.write("# rank N a1 a2 a3 a4 a6 A B badprimes   (short model y^2 = x^3 + A x + B, A = -27 c4, B = -54 c6)\n")
    for r, N, ain in sel:
        E = pari.ellinit(ain)
        assert int(pari.ellglobalred(E)[0]) == N and int(pari.ellanalyticrank(E)[0]) == r
        A, B = -27 * int(E[9]), -54 * int(E[10])
        bad = [int(p) for p in pari.factor(N)[0]]
        f.write(f"{r} {N} {' '.join(map(str, ain))} {A} {B} {','.join(map(str, bad))}\n")
print(len(sel), "curves")
