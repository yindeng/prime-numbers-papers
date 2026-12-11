"""Exp 305: grade pred305.txt.  Reads theory305.txt, hist305_out.txt, joint305_*.txt.  Usage: python3 grade305.py > grade305_out.txt"""
import math, cmath, re, collections
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
dial = lambda e: -cmath.exp(1j * e)
# theory
LOM, SD, MEM = {}, {}, {}
for l in open('theory305.txt'):
    if l.startswith('LOM'):
        x = int(re.search(r'x=(\d+)', l).group(1)); LOM[x] = (float(re.search(r'pred=([-+.\de]+)', l).group(1)), float(re.search(r'eps_star=([-+.\de]+)', l).group(1)))
    elif l.startswith('SD'):
        x = int(re.search(r'x=(\d+)', l).group(1)); e = float(re.search(r'eps=([-+.\de]+)', l).group(1))
        SD[(x, e)] = complex(float(re.search(r're=([-+.\de]+)', l).group(1)), float(re.search(r'im=([-+.\de]+)', l).group(1)))
    elif l.startswith('MEM'):
        e = float(re.search(r'eps=([-+.\de]+)', l).group(1)); w = re.search(r'win=(\w+)', l).group(1); h = int(re.search(r' h=(\d+)', l).group(1))
        MEM[(e, w, h)] = float(re.search(r' M=([-+]?[0-9.]+e[-+][0-9]+)', l).group(1))
# (A)
N = collections.defaultdict(dict)
for l in open('hist305_out.txt'):
    if l.startswith('N '): _, x, k, c = l.split(); N[int(x)][int(k)] = int(c)
XS = sorted(N); assert XS == [10 ** 8, 10 ** 9, 10 ** 10, 10 ** 11], XS
S = lambda e, x: sum(c * dial(e) ** k for k, c in N[x].items())
Lx = {x: sum(c * (-1) ** k for k, c in N[x].items()) for x in XS}
ok1 = True
print("A1  sum lambda(n) Omega(n): measured vs Selberg-Delange (4 terms) vs leading term zeta(2) x/log^2 x")
for x in XS:
    m = sum(c * (-1) ** k * k for k, c in N[x].items()); p = LOM[x][0]; tol = 3 * math.sqrt(x) * math.log(math.log(x)) + 0.005 * abs(p)
    lead = math.pi ** 2 / 6 * x / math.log(x) ** 2; ok = abs(m - p) <= tol; ok1 &= ok
    print(f"    x={x:.0e}: measured {m:+.6e}  pred {p:+.6e}  (diff {m - p:+.3e}, tol {tol:.2e}, {(m-p)/p:+.4%})  leading {lead:.4e} ({(m-lead)/m:+.1%} off)  L(x) = {Lx[x]:+d}")
print(f"A1 -> {P(ok1)}")
fails = 0; print("A2  |S - SD| / sqrt(x) at x = 1e10, 1e11")
for x in XS[2:]:
    row = []
    for e in sorted({e for (xx, e) in SD if xx == x}):
        d = abs(S(e, x) - SD[(x, e)]) / math.sqrt(x); fails += d > 2; row.append(f"{e:g}:{d:.2f}")
    print(f"    x={x:.0e}: " + '  '.join(row))
print(f"A2 failures {fails} of 18 (<= 2) -> {P(fails <= 2)}")
okA, okB, na, nb = True, True, 0, 0
print("A3  crossover: |S-SD|/|SD| for eps >= 10 eps*;  |S-L|/sqrt x for eps <= eps*/3")
for x in XS:
    es = LOM[x][1]
    for e in sorted({e for (xx, e) in SD if xx == x}):
        s = S(e, x)
        if e >= 10 * es: r = abs(s - SD[(x, e)]) / abs(SD[(x, e)]); okA &= r <= 0.25; na += 1; print(f"    x={x:.0e} eps={e:g} (bias side) |S-SD|/|SD| = {r:.3f}")
        elif e <= es / 3: r = abs(s - Lx[x]) / math.sqrt(x); okB &= r <= 0.35; nb += 1; print(f"    x={x:.0e} eps={e:g} (parity side) |S-L|/sqrt x = {r:.3f}")
print(f"A3 (a) {na} cells -> {P(okA)};  (b) {nb} cells -> {P(okB)}")
# (B)
def joint(path):
    M = collections.defaultdict(dict); H = collections.defaultdict(dict)
    for l in open(path):
        t = l.split()
        if not t: continue
        if t[0] == 'M': M[int(t[1])][int(t[2])] = int(t[3])
        elif t[0] == 'H': H[(int(t[1]), int(t[2]))][(int(t[3]), int(t[4]))] = int(t[5])
    return M, H
WIN = {'W3': 'joint305_1000000000000.txt', 'W4': 'joint305_100000000000000.txt'}
EPS = sorted({k[0] for k in MEM}); f1 = 0; small = []; ratios = []
print("B1  memory cells: eps window h: measured Re M, sigma, predicted")
for wn, path in WIN.items():
    M, H = joint(path)
    for e in EPS:
        z = dial(e); w = z.conjugate()
        for h in (1, 2, 3, 6):
            vals = []
            for s in range(10):
                n = sum(M[s].values()); m = sum(c * z ** a for a, c in M[s].items()) / n
                j = sum(c * z ** a * w ** b for (a, b), c in H[(h, s)].items()) / n
                vals.append((j - m * m.conjugate()).real)
            mm, sg = float(np.mean(vals)), float(np.std(vals, ddof=1) / math.sqrt(10)); pr = MEM[(e, wn, h)]
            bad = abs(mm - pr) > 3 * sg + 0.05 * abs(pr); f1 += bad
            if e <= 0.5 + 1e-9: small.append(mm / sg)
            if abs(pr) >= 2.4e-4: ratios.append((e, mm / pr, sg / abs(pr)))
            print(f"    eps={e:.3f} {wn} h={h}: {mm:+.3e} +- {sg:.1e}  pred {pr:+.3e}  z={(mm-pr)/sg:+.2f}{'  FAIL' if bad else ''}")
print(f"B1 failures {f1} of 56 (<= 4) -> {P(f1 <= 4)}")
sm = np.array(small); rms = math.sqrt(np.mean(sm ** 2))
print(f"B2 eps <= 0.5: max |Re M|/sigma = {np.max(np.abs(sm)):.2f} (<= 3.5), rms = {rms:.2f} in [0.5, 1.6] -> {P(np.max(np.abs(sm)) <= 3.5 and 0.5 <= rms <= 1.6)}")
def wmean(rs):
    w = np.array([1 / s ** 2 for _, _, s in rs]); v = np.array([r for _, r, _ in rs]); return float(np.sum(w * v) / np.sum(w))
allm = wmean(ratios); a = wmean([r for r in ratios if abs(r[0] - math.pi / 2) < 1e-6]); b = wmean([r for r in ratios if r[0] in (1.0, 1.25)])
print(f"B3 {len(ratios)} cells: weighted mean ratio {allm:.3f} in [0.9, 1.1]; pi/2 cells {a:.3f} vs eps in {{1, 1.25}} {b:.3f} (|diff| <= 0.15) -> {P(0.9 <= allm <= 1.1 and abs(a - b) <= 0.15)}")
