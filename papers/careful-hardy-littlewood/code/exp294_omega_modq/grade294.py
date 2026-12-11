"""Exp 294: grade pred294.txt.  Usage: python3 grade294.py > grade294_out.txt
Reads joint294_W1.txt.gz, joint294_W2.txt.gz (joint294 output) and theory294.txt."""
import gzip, math, cmath, re, os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
KM = 64
WIN = {'1e11': ('joint294_W1.txt.gz', 1e11 + 5e8), '1e13': ('joint294_W2.txt.gz', 1e13 + 5e8)}
DIALS = {'q2': -1 + 0j, 'q3': cmath.exp(2j * math.pi / 3), 'q4': 1j, 'q6': cmath.exp(2j * math.pi / 6)}
th = open('theory294.txt').read()
KD = {int(m[1]): (float(m[2]), float(m[3])) for m in re.finditer(r"COV h=(\d+) K=(\S+) D=(\S+)", th)}
MP = {}
for m in re.finditer(r"MEM dial=(\S+) y=(\S+) h=(\d+) .* m=(\S+)j M=(\S+)j", th):
    MP[(m[1], m[2], int(m[3]))] = (complex(m[4] + 'j'), complex(m[5] + 'j'))
def load(fn):
    H = {}; M1 = {}
    for l in gzip.open(fn, 'rt'):
        t = l.split()
        if t[0] == 'H':
            h, s, a, b, c = map(int, t[1:]); H.setdefault(h, np.zeros((10, KM, KM)))[s, a, b] = c
        elif t[0] == 'M':
            s, a, c = map(int, t[1:]); M1.setdefault(s, np.zeros(KM))[a] = c
    return H, M1
k = np.arange(KM)
def stats(T, z):
    """T: (KM, KM) histogram -> (Cov, M_z, m_z(row), m_w(col)) with w = conj z."""
    n = T.sum(); ra = T.sum(1) / n; cb = T.sum(0) / n; w = z.conjugate()
    Ea, Eb = (ra * k).sum(), (cb * k).sum(); Eab = (T * np.outer(k, k)).sum() / n
    zk, wk = z ** k, w ** k
    Ezw = (T * np.outer(zk, wk)).sum() / n; mz = (ra * zk).sum(); mw = (cb * wk).sum()
    return Eab - Ea * Eb, Ezw - mz * mw, mz, mw
def est(Hs, f):
    vals = np.array([f(Hs[s]) for s in range(10)]); tot = f(Hs.sum(0))
    return tot, vals.std(ddof=1) / math.sqrt(10)
print(provenance_line())
P = lambda ok: 'PASS' if ok else 'FAIL'
res = {}
for wn, (fn, y) in WIN.items():
    H, M1 = load(fn); L = math.log(y)
    # P1
    worst = 0; rows = []
    for h in sorted(H):
        c, sc = est(H[h], lambda T: stats(T, 1j)[0].real)
        K, D = KD[h]; r = c - K - D / L; rows.append((h, c, K + D / L, r, r * L * L)); worst = max(worst, abs(r))
    ok1 = worst <= 5 / L ** 2
    print(f"[{wn}] P1 covariance law: max |Cov-K-D/L| = {worst:.5f} (tol 5/L^2 = {5/L**2:.5f}); rms (resid*L^2) = {np.sqrt(np.mean([x[4]**2 for x in rows])):.2f} -> {P(ok1)}")
    for h, c, p, r, rl in rows:
        if h in (1, 2, 3, 4, 6, 12, 22, 24, 30, 60, 105, 165, 199): print(f"   h={h:3d} Cov={c:+.5f} pred={p:+.5f} bareK={KD[h][0]:+.5f} resid*L^2={rl:+.2f}")
    res[(wn, 'P1')] = ok1
    # P2, P3, P5
    fails = 0; mem1 = {}
    for q in ('q3', 'q4', 'q6'):
        z = DIALS[q]
        for h in (1, 2, 3, 4, 6, 12, 30):
            Mm, sM = est(H[h], lambda T: stats(T, z)[1]); sM = abs(sM)
            mpred, Mpred = MP[(q, wn, h)]
            ok = abs(Mm - Mpred) <= 3 * sM + 0.02 * abs(Mpred); fails += not ok
            if h == 1: mem1[q] = (abs(Mm), sM, abs(Mpred))
            print(f"   {q} h={h:2d} M_meas={Mm.real:+.4e}{Mm.imag:+.1e}j M_pred={Mpred.real:+.4e} sigma={sM:.1e} dev/sig={abs(Mm-Mpred)/sM:5.1f} rel={abs(Mm-Mpred)/abs(Mpred):.3f} {'ok' if ok else 'MISS'}")
    print(f"[{wn}] P2 memory at roots of unity: {21-fails}/21 cells within tolerance -> (graded over both windows)")
    res[(wn, 'P2fails')] = fails
    order = mem1['q6'][0] > mem1['q4'][0] > mem1['q3'][0] > 4 * mem1['q3'][1]
    r64 = (mem1['q6'][0] / mem1['q4'][0]) / (mem1['q6'][2] / mem1['q4'][2]); r43 = (mem1['q4'][0] / mem1['q3'][0]) / (mem1['q4'][2] / mem1['q3'][2])
    ok3 = order and abs(r64 - 1) <= 0.10 and abs(r43 - 1) <= 0.35
    print(f"[{wn}] P3 hierarchy at h=1: |M| q6 {mem1['q6'][0]:.3e} > q4 {mem1['q4'][0]:.3e} > q3 {mem1['q3'][0]:.3e} (q3 at {mem1['q3'][0]/mem1['q3'][1]:.1f} sigma); ratio/theory q6/q4 {r64:.3f}, q4/q3 {r43:.3f} -> {P(ok3)}")
    res[(wn, 'P3')] = ok3
    ok5 = True
    for q in ('q3', 'q4', 'q6'):
        mm, sm = est(H[1], lambda T: stats(T, DIALS[q])[2]); msd = MP[(q, wn, 1)][0]
        o = abs(mm - msd) <= 3 * abs(sm) + 0.005 * abs(msd); ok5 &= o
        print(f"   one-point {q}: m_meas={mm:.5f} m_SD={msd:.5f} sigma={abs(sm):.1e} rel={abs(mm-msd)/abs(msd):.4f}")
    print(f"[{wn}] P5 one-point Selberg-Delange -> {P(ok5)}"); res[(wn, 'P5')] = ok5
    # P4 parity
    lam, sl = est(H[1], lambda T: stats(T, -1 + 0j)[2].real); kub = {'1e11': 8.1e-4, '1e13': 5.8e-4}[wn]
    zs = []
    for h in sorted(H):
        Mm, sM = est(H[h], lambda T: stats(T, -1 + 0j)[1].real); zs.append(Mm / sM)
    zs = np.array(zs); ok4 = abs(lam) <= 4 * sl and abs(kub - lam) >= 10 * sl and abs(zs).max() <= 4 and 0.6 <= np.sqrt(np.mean(zs ** 2)) <= 1.4
    print(f"[{wn}] P4 parity: mean lambda {lam:+.2e} (sigma {sl:.1e}, {lam/sl:+.1f} sigma; no-Gamma model {kub:.1e} is {(kub-lam)/sl:.0f} sigma away); M_q2 over {len(zs)} lags: max|z| {abs(zs).max():.2f}, rms {np.sqrt(np.mean(zs**2)):.2f} -> {P(ok4)}")
    res[(wn, 'P4')] = ok4
f2 = res[('1e11', 'P2fails')] + res[('1e13', 'P2fails')]
print(f"SUMMARY P1 {P(res[('1e11','P1')] and res[('1e13','P1')])}; P2 {42-f2}/42 within tolerance (<= 2 misses allowed) -> {P(f2 <= 2)}; "
      f"P3 {P(res[('1e11','P3')] and res[('1e13','P3')])}; P4 {P(res[('1e11','P4')] and res[('1e13','P4')])}; P5 {P(res[('1e11','P5')] and res[('1e13','P5')])}")
