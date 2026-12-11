"""Exp 718: grade pred718.txt. usage: grade718.py OUT_l ... (one lval718 output per l). Fresh range for l = 19: N > 3000."""
import math, re, sys
def ratio(x):
    """x = r/Omega: return (u, v) with x ~ (u/v)^2, v <= 12, or None."""
    if abs(x) < 1e-6: return (0, 1)
    if x < 0: return None
    for v in range(1, 13):
        u = math.sqrt(x) * v
        if abs(u - round(u)) < 1e-5 * max(1, u): return (round(u), v)
    return None
allp = {1: True, 2: True, 3: True}; zeros = 0; seen = set()
for fn in sys.argv[1:]:
    rows = []; l = None
    for line in open(fn):
        m = re.match(r"# lval718 l=(\d+)", line)
        if m: l = int(m[1])
        if line[0].isdigit():
            N, r, a = line.split(); rows.append((int(N), float(r), int(a)))
    fresh = [x for x in rows if l != 19 or x[0] > 3000]
    om = min(r for N, r, a in rows if r > 1e-6)
    rat = {N: ratio(r / om) for N, r, a in rows}
    p1 = all(rat[N] is not None for N, r, a in fresh)
    kap = None; f2 = f3 = 0; nz = 0
    for N, r, a in rows:          # kappa from the first N (in order) with a nonzero rational value mod l
        u, v = rat[N] or (0, 1)
        if u % l and v % l: kap = a * a * pow(u * u, -1, l) * v * v % l; N0 = N; break
    for N, r, a in fresh:
        if rat[N] is None: continue
        u, v = rat[N]
        if (a * a * v * v - kap * u * u) % l: f2 += 1
        if u == 0:
            nz += 1
            if a % l: f3 += 1
    denoms = sorted({rat[N][1] for N, r, a in fresh if rat[N]})
    print(f"l={l} N fresh {len(fresh)} Omega {om:.10f} denominators {denoms} kappa {kap} (from N={N0}) "
          f"P1 {'ok' if p1 else 'FAIL'} P2 failures {f2} P3 zeros {nz} with a!=0 {f3}")
    seen.add(l); allp[1] &= p1; allp[2] &= f2 == 0; allp[3] &= f3 == 0; zeros += nz
allp[3] &= zeros > 0
if seen != {11, 17, 19, 29, 31, 37}:   # all six primes are required (review)
    print(f"missing primes {sorted({11, 17, 19, 29, 31, 37} - seen)}"); allp = {1: False, 2: False, 3: False}
for k in (1, 2, 3): print(f"P{k} {'PASS' if allp[k] else 'FAIL'}")
