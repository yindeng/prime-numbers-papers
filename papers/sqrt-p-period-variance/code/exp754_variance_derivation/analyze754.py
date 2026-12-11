"""Exp 754: decompose Var(Z) of the √p period into palindrome half-sums, to derive the levels.
Z = (log eps - lambda*l)/sqrt(l). Data columns p l c SL SR (decomp754): SL,SR = sums of the per-step
logs g_i over the first floor(l/2) and remaining steps, so log eps = SL + SR.
Shows: (1) for even l, SL - SR = -ln 2 EXACTLY (per prime, machine precision); hence the exact per-prime
relation Z = 2 Z_L + ln2/sqrt(l) (Z_L = (SL - lambda*floor(l/2))/sqrt(l)), so Var(Z | l) = 4 Var(Z_L | l)
exactly at fixed period length l, while pooled over the l-mix Var(Z) = 4 Var(Z_L) + Var(ln2/sqrt(l))
+ 4 Cov(Z_L, ln2/sqrt(l)) carries a small (~0.3-0.6%) offset correction;
(2) the levels reduce to the single half-period variance Var(Z_L)/sig2, ~0.5 (free half-walk) at c=3,
suppressed below at c<=2, enhanced above at larger c;
(3) the multiplier Var(Z)/Var(Z_L) is ~4 for BOTH parities (odd l slightly >4: unequal halves r>1 with
rho<1 nearly compensating). The lower odd-l level (1.7 vs 2.5 sig2) is NOT a smaller multiplier -- it is
a smaller Var(Z_L); the N(eps)=(-1)^l split lives in Var(Z_L) itself.
Usage: python3 analyze754.py decomp_1e7.txt [decomp_1e8.txt ...]"""
import sys, numpy as np, math
from collections import defaultdict

LAM = math.pi * math.pi / (12 * math.log(2)); SIG2 = 0.8618; LN2 = math.log(2)

def load(path):
    d = np.loadtxt(path); l, c, SL, SR = d[:, 1].astype(int), d[:, 2].astype(int), d[:, 3], d[:, 4]
    m = l >= 50
    return l[m], c[m], SL[m], SR[m]

for path in sys.argv[1:]:
    l, c, SL, SR = load(path); ev = (l % 2 == 0)
    h = l // 2
    DL = SL - LAM * h; DR = SR - LAM * (l - h)
    Z = (SL + SR - LAM * l) / np.sqrt(l); ZL = DL / np.sqrt(l); ZR = DR / np.sqrt(l)
    print(f"\n=== {path}  (n={len(l)}, even-l {ev.sum()}, odd-l {(~ev).sum()}) ===")
    diff = SL[ev] - SR[ev]
    print(f"  [exact, per prime] even l: SL - SR = {diff.mean():.9f}  (= -ln2 = {-LN2:.9f}); "
          f"max|SL-SR+ln2| = {np.max(np.abs(diff + LN2)):.1e}")
    # pooled doubling decomposition (even l): Z = 2 ZL + ln2/sqrt(l)
    off = LN2 / np.sqrt(l[ev])
    vZ = np.var(Z[ev], ddof=1); vZL = np.var(ZL[ev], ddof=1)
    voff = np.var(off, ddof=1); cov = np.cov(ZL[ev], off, ddof=1)[0, 1]
    print(f"  [doubling, even l] pooled Var(Z)/s2 = {vZ/SIG2:.4f}")
    print(f"        = 4 Var(Z_L)/s2 {4*vZL/SIG2:.4f} + Var(offset)/s2 {voff/SIG2:.4f} "
          f"+ 4 Cov/s2 {4*cov/SIG2:.4f}  (sum {(4*vZL+voff+4*cov)/SIG2:.4f})")
    print(f"        -> 4x holds to {100*(vZ/(4*vZL)-1):+.2f}% pooled; the excess is the l-mix of the ln2/sqrt(l) offset")
    # conditional on fixed l (exact doubling): pool the ratio over l-bins with enough primes
    byl = defaultdict(list)
    for i in np.where(ev)[0]: byl[int(l[i])].append(i)
    num = den = 0.0; nb = 0
    for ll, idx in byl.items():
        if len(idx) < 60: continue
        idx = np.array(idx); num += np.var(Z[idx], ddof=1) * len(idx); den += 4 * np.var(ZL[idx], ddof=1) * len(idx); nb += 1
    if nb:
        print(f"  [doubling, fixed l] weighted mean Var(Z|l) / 4Var(Z_L|l) = {num/den:.4f} over {nb} l-bins (>=60 primes)")
    print(f"  Var(Z_L)/sig2 and multiplier Var(Z)/Var(Z_L), by cycle count c:")
    print(f"    {'c':>3} {'parity':>7} {'n':>6} {'Var(Z_L)/s2':>12} {'rho(L,R)':>9} {'r=VR/VL':>8} {'mult':>6} {'Var(Z)/s2':>10}")
    for cc in range(1, 9):
        for par, pm in [(ev, 'N+'), (~ev, 'N-')]:
            mk = (c == cc) & par
            if mk.sum() >= 40:
                vzl = np.var(ZL[mk], ddof=1); vzr = np.var(ZR[mk], ddof=1)
                rho = np.corrcoef(ZL[mk], ZR[mk])[0, 1]; vz = np.var(Z[mk], ddof=1)
                print(f"    {cc:>3} {pm:>7} {mk.sum():>6} {vzl/SIG2:>12.3f} {rho:>+9.3f} {vzr/vzl:>8.3f} {vz/vzl:>6.3f} {vz/SIG2:>10.3f}")
    # pooled c>=3 by parity (the two 'jumpy' levels) and c<=2 floor
    for par, pm in [(ev, 'N+ (even l)'), (~ev, 'N- (odd l)')]:
        mk = (c >= 3) & par
        vz = np.var(Z[mk], ddof=1); vzl = np.var(ZL[mk], ddof=1)
        rho = np.corrcoef(ZL[mk], ZR[mk])[0, 1]
        print(f"  c>=3 {pm:12s}: Var(Z)/s2 = {vz/SIG2:.3f}  = Var(Z_L)/s2 {vzl/SIG2:.3f} x mult {vz/vzl:.3f} (rho {rho:+.3f})")
    mk = c <= 2
    print(f"  c<=2            : Var(Z)/s2 = {np.var(Z[mk],ddof=1)/SIG2:.3f}  (Var(Z_L)/s2 {np.var(ZL[mk],ddof=1)/SIG2:.3f})")
    print(f"  => the three levels are three values of Var(Z_L); the multiplier is ~4 throughout "
          f"(even {np.var(Z[ev&(c>=3)],ddof=1)/np.var(ZL[ev&(c>=3)],ddof=1):.2f}, odd {np.var(Z[(~ev)&(c>=3)],ddof=1)/np.var(ZL[(~ev)&(c>=3)],ddof=1):.2f}).")
