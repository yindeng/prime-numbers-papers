"""Exp 719: grade pred719.txt. usage: grade719.py OUT41 OUT43 OUT61 OUT73"""
import math, re, sys
FROZEN = {41: (16, 11), 43: (16, 17)}
def sq(x):
    if abs(x) < 1e-6: return 0
    if x < 0: return None          # negative beyond the zero tolerance is invalid (review)
    b = math.sqrt(max(x, 0)); return round(b) if abs(b - round(b)) < 1e-5 * max(1, b) else None
def cands(c1, c2, b1, b2, l): return {(s1 * c1 * b1 + s2 * c2 * b2) % l for s1 in (1, -1) for s2 in (1, -1)}
ok = {1: True, 2: True, 3: True, 4: True}; seen = set(); zeros = 0
for fn in sys.argv[1:]:
    rows = []; l = None
    for line in open(fn):
        m = re.match(r"# two719 l=(\d+)", line)
        if m: l = int(m[1])
        if line[0].isdigit():
            N, rf, rg, a = line.split(); rows.append((int(N), float(rf), float(rg), int(a)))
    seen.add(l); fit = [x for x in rows if x[0] <= 3000]; fresh = [x for x in rows if x[0] > 3000]
    of = min(r for N, r, g, a in fit if r > 1e-6); og = min(g for N, r, g, a in fit if g > 1e-6)
    B = [(N, sq(r / of), sq(g / og), a) for N, r, g, a in rows]
    nonsq = sum(1 for N, b1, b2, a in B if N > 3000 and (b1 is None or b2 is None)); ok[1] &= nonsq == 0
    Bf = [x for x in B if x[0] <= 3000 and None not in x]; Bn = [x for x in B if x[0] > 3000 and None not in x]
    if l in FROZEN: c = FROZEN[l]; fitinfo = 'frozen'
    else:
        sc = sorted(((sum(1 for N, b1, b2, a in Bf if a % l not in cands(c1, c2, b1, b2, l)), c1, c2)
                     for c1 in range(l) for c2 in range(l)))
        best = sc[0][0]; tied = [(c1, c2) for f, c1, c2 in sc if f == best]
        # c and -c give the same candidate sets; count classes up to sign of each
        classes = {(min(c1, -c1 % l), min(c2, -c2 % l)) for c1, c2 in tied}
        c = tied[0]; fitinfo = f'fit failures {best}, tied classes {sorted(classes)}'
        ok[3] &= best == 0 and len(classes) == 1
    fails = sum(1 for N, b1, b2, a in Bn if a % l not in cands(c[0], c[1], b1, b2, l))
    chance = sum(len(cands(c[0], c[1], b1, b2, l)) / l for N, b1, b2, a in Bn)
    z = [x for x in Bn if x[1] == 0 and x[2] == 0]; zbad = sum(1 for x in z if x[3] % l); zeros += len(z)
    key = 2 if l in FROZEN else 3
    ok[key] &= fails == 0 and len(Bn) > 0
    ok[4] &= zbad == 0
    print(f"l={l} c={c} ({fitinfo}) Omega_f {of:.8f} Omega_g {og:.8f} fresh N {len(Bn)} non-squares {nonsq} "
          f"failures {fails} expected by chance {len(Bn) - chance:.1f} double zeros {len(z)} with a!=0 {zbad}")
if seen != {41, 43, 61, 73}: print('missing primes', sorted({41, 43, 61, 73} - seen)); ok = {k: False for k in ok}
for k in (1, 2, 3, 4): print(f"P{k} {'PASS' if ok[k] else 'FAIL'}")
