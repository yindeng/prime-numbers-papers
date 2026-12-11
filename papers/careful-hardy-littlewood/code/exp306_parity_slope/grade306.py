"""Exp 306: grade parts (A) and (C) of pred306.txt.  Usage: python3 grade306.py > grade306_out.txt"""
import math, re, collections
import numpy as np, mpmath as mp
P = lambda ok: 'PASS' if ok else 'FAIL'
T = {}; T0 = {}
for l in open('theory306.txt'):
    if l.startswith('SLOPE'):
        w = re.search(r'win=(\w+)', l).group(1); h = int(re.search(r' h=(\d+)', l).group(1)); k = int(re.search(r' k=(\d+)', l).group(1))
        T[(w, h, k)] = float(re.search(r' T=([-+]?[0-9.]+e[-+][0-9]+)', l).group(1)); T0[(w, h, k)] = float(re.search(r' T0=([-+]?[0-9.]+e[-+][0-9]+)', l).group(1))
def joint(path):
    M = collections.defaultdict(dict); H = collections.defaultdict(dict)
    for l in open(path):
        t = l.split()
        if not t or t[0] == '#': continue
        if t[0] == 'M': M[int(t[1])][int(t[2])] = int(t[3])
        elif t[0] == 'H': H[(int(t[1]), int(t[2]))][(int(t[3]), int(t[4]))] = int(t[5])
    return M, H
WIN = {'W5': 'joint306_2000000000000.txt', 'W6': 'joint306_200000000000000.txt'}
fail = 0; c2p = c2z = 0.0; zs = []
print("A: cell  T_meas +- sigma | T_pred (memoryless T0) | P_k/sigma")
for wn, path in WIN.items():
    M, H = joint(path)
    for h in (1, 2, 3, 6):
        for k in range(1, 7):
            tv, pv = [], []
            for s in range(10):
                n = sum(M[s].values()); row = {b: c for (a, b), c in H[(h, s)].items() if a == k}
                tv.append(sum(c * (-1) ** b * b for b, c in row.items()) / n); pv.append(sum(c * (-1) ** b for b, c in row.items()) / n)
            tm, ts = np.mean(tv), np.std(tv, ddof=1) / math.sqrt(10); pm, ps = np.mean(pv), np.std(pv, ddof=1) / math.sqrt(10)
            tp, t0 = T[(wn, h, k)], T0[(wn, h, k)]; bad = abs(tm - tp) > 3 * ts + 0.05 * abs(tp); fail += bad
            st = math.sqrt(ts ** 2 + (0.05 * tp) ** 2); c2p += ((tm - tp) / st) ** 2; c2z += ((tm - t0) / st) ** 2; zs.append(pm / ps)
            print(f"  {wn} h={h} k={k}: {tm:+.3e} +- {ts:.1e} | pred {tp:+.3e} ({(tm-tp)/ts:+.2f} sig) T0 {t0:+.3e} | P/sig {pm/ps:+.2f}{'  FAIL' if bad else ''}")
print(f"S1 failures {fail} of 48 (<= 4) -> {P(fail <= 4)}")
print(f"S2 chi2 vs law {c2p:.1f} (<= 73.7); vs memoryless slope {c2z:.1f} (>= 300) -> {P(c2p <= 73.7 and c2z >= 300)}")
zs = np.array(zs); rms = math.sqrt(np.mean(zs ** 2)); n4 = int(np.sum(np.abs(zs) > 4))
print(f"S3 zeroth order P_k/sigma: rms {rms:.2f} in [0.6, 1.5], cells > 4.0: {n4} (<= 1), max {np.max(np.abs(zs)):.2f} -> {P(0.6 <= rms <= 1.5 and n4 <= 1)}")
# (C)
mp.mp.dps = 60
N = collections.defaultdict(dict)
for l in open('../exp305_near_parity/hist305_out.txt'):
    if l.startswith('N '): _, x, k, c = l.split(); N[int(x)][int(k)] = int(c)
ok1 = ok2 = ok3 = True
print("C: zeros of P_x(z) = sum_k N_k z^k")
for x in sorted(N):
    K = max(N[x]); coeffs = [mp.mpf(N[x].get(k, 0)) for k in range(K, -1, -1)]
    roots = mp.polyroots(coeffs, maxsteps=500, extraprec=400)
    inner = sorted([r for r in roots if abs(r) <= 1.5], key=lambda r: abs(r))
    L = sum(c * (-1) ** k for k, c in N[x].items()); LO = sum(c * (-1) ** k * k for k, c in N[x].items()); N1 = N[x][1]
    real = all(abs(mp.im(r)) < 1e-30 and mp.re(r) < 0 for r in inner)
    c1 = len(inner) == 2 and real; ok1 &= c1
    r0 = inner[0] if inner else None; r1 = inner[1] if len(inner) > 1 else None
    c2 = r0 is not None and abs(r0 - (-1 / mp.mpf(N1))) <= 0.01 / N1; ok2 &= c2
    newton = -1 + mp.mpf(L) / LO
    c3 = r1 is not None and abs(r1 - newton) <= 0.05 * abs(newton + 1) and abs(r1) > 1; ok3 &= c3
    others = sorted([r for r in roots if abs(r) > 1.5], key=lambda r: abs(r))[:6]
    print(f"  x={x:.0e}: degree {K}; zeros in |z|<=1.5: {[mp.nstr(r, 10) for r in inner]}")
    print(f"     -1/N1 = {mp.nstr(-1/mp.mpf(N1), 10)};  Newton -1 + L/sum(lambda Omega) = {mp.nstr(newton, 12)} (offset {mp.nstr(newton + 1, 4)})")
    print(f"     next zeros: {[mp.nstr(r, 6) for r in others]}")
print(f"C1 -> {P(ok1)};  C2 -> {P(ok2)};  C3 -> {P(ok3)}")
