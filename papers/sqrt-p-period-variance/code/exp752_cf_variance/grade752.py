"""Exp 752: √p period variance organized by cycle count h=round(T/l). Tests P1-P4 of pred752.txt.
Usage: python3 grade752.py raw_1e6.txt raw_1e7.txt raw_1e8.txt"""
import sys, numpy as np

SIG2 = 0.8618  # exp 639

def load(path):
    d = np.loadtxt(path); p, l, T, D = d[:, 0], d[:, 1], d[:, 2], d[:, 3]
    m = l >= 50
    return l[m], T[m].astype(float), D[m]

def table(path):
    l, T, D = load(path); Z = D / np.sqrt(l); f = l / T; h = np.round(T / l).astype(int)
    rows = {}
    for hh in range(1, 9):
        s = h == hh
        if s.sum() >= 30:
            rows[hh] = (int(s.sum()), np.var(Z[s], ddof=1) / SIG2, float(np.mean(f[s])), float(np.mean(1 - f[s])))
    # h>=3 pooled
    s3 = h >= 3
    pooled3 = (int(s3.sum()), np.var(Z[s3], ddof=1) / SIG2) if s3.sum() >= 30 else None
    # h=1 long/short split at median l
    s1 = h == 1; l1 = l[s1]; Z1 = Z[s1]; med = np.median(l1)
    lo = Z1[l1 <= med]; hi = Z1[l1 > med]
    split = (np.var(lo, ddof=1) / SIG2, np.var(hi, ddof=1) / SIG2)
    return rows, pooled3, split, (np.var(Z, ddof=1) / SIG2, len(Z))

paths = sys.argv[1:4]
labels = ['1e6(calib)', '1e7(test)', '1e8(test)']
res = {}
for lab, path in zip(labels, paths):
    rows, pooled3, split, (allv, n) = table(path)
    res[lab] = (rows, pooled3, split)
    print(f"\n=== {lab}  ({path}, n={n}, overall Var/sig2={allv:.3f}) ===")
    print(f"  {'h':>2} {'n':>6} {'Var/sig2':>9} {'mean f':>7} {'null(1-f)':>9}")
    for hh, (nn, v, mf, nf) in rows.items():
        print(f"  {hh:>2} {nn:>6} {v:>9.3f} {mf:>7.3f} {nf:>9.3f}")
    if pooled3:
        print(f"  h>=3 pooled: n={pooled3[0]}, Var/sig2={pooled3[1]:.3f}")
    print(f"  h=1 split: short-l {split[0]:.3f}  long-l {split[1]:.3f}")

print("\n# GRADES (tests on 1e7 and 1e8)")
def g(lab, hh):
    return res[lab][0].get(hh)
# P1: h=1 and h=2 in [0.40,0.80]; h=3 and h>=3 pooled >=1.2
p1 = True
for lab in ['1e7(test)', '1e8(test)']:
    r = res[lab][0]; pooled3 = res[lab][1]
    c1 = 0.40 <= r[1][1] <= 0.80; c2 = 0.40 <= r[2][1] <= 0.80
    c3 = r[3][1] >= 1.2; cp = pooled3[1] >= 1.2
    ok = c1 and c2 and c3 and cp; p1 &= ok
    print(f"P1 {lab}: h1={r[1][1]:.3f} h2={r[2][1]:.3f} h3={r[3][1]:.3f} h>=3={pooled3[1]:.3f} -> {'ok' if ok else 'FAIL'}")
print(f"P1 overall: {'PASS' if p1 else 'FAIL'}")
# P2: h=1 value > 0.30 (sampling null would give <0.15)
p2 = True
for lab in ['1e7(test)', '1e8(test)']:
    r = res[lab][0]; v1 = r[1][1]; null1 = r[1][3]
    ok = v1 > 0.30 and v1 > 2 * null1; p2 &= ok
    print(f"P2 {lab}: h1 Var/sig2={v1:.3f} vs sampling null (1-f)={null1:.3f} -> {'ok (rejected null)' if ok else 'FAIL'}")
print(f"P2 overall: {'PASS' if p2 else 'FAIL'}")
# P3: h=1 agrees across decades within +-0.10; h>=3 pooled >=1.2 all
h1s = [res[l][0][1][1] for l in labels]
p3a = max(h1s) - min(h1s) <= 0.10
p3b = all(res[l][1][1] >= 1.2 for l in labels)
print(f"P3: h=1 across decades = {[round(x,3) for x in h1s]} (spread {max(h1s)-min(h1s):.3f}<=0.10): {p3a}; h>=3>=1.2 all: {p3b} -> {'PASS' if (p3a and p3b) else 'FAIL'}")
# P4: within h=1, long-l steadier than short-l, on 1e7 and 1e8
p4 = True
for lab in ['1e7(test)', '1e8(test)']:
    sh, lo = res[lab][2]
    ok = lo < sh; p4 &= ok
    print(f"P4 {lab}: h=1 short-l {sh:.3f} vs long-l {lo:.3f} -> {'ok' if ok else 'FAIL'}")
print(f"P4 overall: {'PASS' if p4 else 'FAIL'}")
