"""Exp 753: is the √p period-variance level set by the fundamental unit's norm N(eps)=(-1)^l?
Grades P1-P4 of pred753.txt on the two BLIND decades. Data columns: p l T D hc (hc=h+).
Usage: python3 grade753.py blind_2e7.txt blind_2e8.txt"""
import sys, numpy as np

SIG2 = 0.8618  # exp 639

def load(path):
    d = np.loadtxt(path); l, T, D, hp = d[:, 1], d[:, 2], d[:, 3], d[:, 4]
    m = l >= 50
    l, T, D, hp = l[m].astype(int), T[m], D[m], hp[m].astype(int)
    Z = D / np.sqrt(l)
    neven = (l % 2 == 0)   # N(eps) = +1 iff l even
    return l, Z, hp, neven

def var(Z, s):
    return float(np.var(Z[s], ddof=1) / SIG2), int(s.sum())

labels = ['D1 (2e7, blind)', 'D2 (2e8, blind)']
paths = sys.argv[1:3]
R = {}
for lab, path in zip(labels, paths):
    l, Z, hp, neven = load(path)
    viol = int(np.sum((hp % 2 == 1) != neven))
    small = hp <= 2; big = hp >= 3
    sN = {
        'small_N+': var(Z, small & neven), 'small_N-': var(Z, small & ~neven),
        'big_N+':   var(Z, big & neven),   'big_N-':   var(Z, big & ~neven),
    }
    R[lab] = (viol, sN, len(l))
    print(f"\n=== {lab}  ({path}, n={len(l)}) ===")
    print(f"  parity-identity (h+ odd <=> l even) violations: {viol}")
    print(f"  h+<=2  N+ (l even): Var/sig2={sN['small_N+'][0]:.3f} (n={sN['small_N+'][1]})"
          f"   N- (l odd): {sN['small_N-'][0]:.3f} (n={sN['small_N-'][1]})")
    print(f"  h+>=3  N+ (odd h+): Var/sig2={sN['big_N+'][0]:.3f} (n={sN['big_N+'][1]})"
          f"   N- (even h+): {sN['big_N-'][0]:.3f} (n={sN['big_N-'][1]})")

print("\n# GRADES")
# P1
p1 = all(R[lab][0] == 0 for lab in labels)
print(f"P1 (exact parity identity): violations {[R[lab][0] for lab in labels]} -> {'PASS' if p1 else 'FAIL'}")
# P2
p2 = True
for lab in labels:
    sN = R[lab][1]; vp = sN['big_N+'][0]; vm = sN['big_N-'][0]
    ok = vp >= 1.9 and vm <= 1.9 and (vp - vm) >= 0.40; p2 &= ok
    print(f"P2 {lab}: big N+ {vp:.3f} (>=1.9), N- {vm:.3f} (<=1.9), gap {vp-vm:.3f} (>=0.40) -> {'ok' if ok else 'FAIL'}")
print(f"P2 overall: {'PASS' if p2 else 'FAIL'}")
# P3
p3 = True
for lab in labels:
    sN = R[lab][1]; vp = sN['small_N+'][0]; vm = sN['small_N-'][0]
    ok = 0.40 <= vp <= 0.80 and 0.40 <= vm <= 0.80 and abs(vp - vm) <= 0.12; p3 &= ok
    print(f"P3 {lab}: small N+ {vp:.3f}, N- {vm:.3f} both in [0.40,0.80], |diff| {abs(vp-vm):.3f} (<=0.12) -> {'ok' if ok else 'FAIL'}")
print(f"P3 overall: {'PASS' if p3 else 'FAIL'}")
# P4
vp = [R[lab][1]['big_N+'][0] for lab in labels]; vm = [R[lab][1]['big_N-'][0] for lab in labels]
p4 = abs(vp[0] - vp[1]) <= 0.35 and abs(vm[0] - vm[1]) <= 0.35
print(f"P4 (stability): big N+ {vp[0]:.3f}/{vp[1]:.3f} (d {abs(vp[0]-vp[1]):.3f}), "
      f"N- {vm[0]:.3f}/{vm[1]:.3f} (d {abs(vm[0]-vm[1]):.3f}), both <=0.35 -> {'PASS' if p4 else 'FAIL'}")
