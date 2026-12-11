"""Exp 752 post-hoc (post-review finding): re-bin the period variance by the GENUINE
cycle count hc (orbits of the reduction map = narrow class number h+(4p)), not by the
pre-registered proxy h=round(T/l). Shows whether the two-level structure is by true cycle
count or only by rounded inverse coverage, and how much the two binnings disagree.
Usage: python3 cyccheck752.py cyc752_1e6.txt cyc752_1e7.txt cyc752_1e8.txt"""
import sys, numpy as np

SIG2 = 0.8618  # exp 639

def load(path):
    d = np.loadtxt(path); l, T, D, hc = d[:, 1], d[:, 2], d[:, 3], d[:, 4]
    m = l >= 50
    return l[m], T[m].astype(float), D[m], hc[m].astype(int)

def report(lab, path):
    l, T, D, hc = load(path); Z = D / np.sqrt(l); f = l / T
    hr = np.round(T / l).astype(int)   # pre-registered proxy
    disagree = np.mean(hc != hr)
    print(f"\n=== {lab}  ({path}, n={len(Z)}) ===")
    print(f"  proxy round(T/l) vs genuine hc disagree on {disagree*100:.1f}% of primes")
    print(f"  {'hc':>3} {'n':>6} {'Var/sig2':>9} {'mean f':>7}")
    rows = {}
    for h in range(1, 9):
        s = hc == h
        if s.sum() >= 30:
            v = np.var(Z[s], ddof=1) / SIG2
            rows[h] = (int(s.sum()), v, float(np.mean(f[s])))
            print(f"  {h:>3} {int(s.sum()):>6} {v:>9.3f} {np.mean(f[s]):>7.3f}")
    s3 = hc >= 3; pooled3 = np.var(Z[s3], ddof=1) / SIG2
    print(f"  hc>=3 pooled: n={int(s3.sum())}, Var/sig2={pooled3:.3f}")
    # hc=1 long/short split
    s1 = hc == 1; l1 = l[s1]; Z1 = Z[s1]; med = np.median(l1)
    sh = np.var(Z1[l1 <= med], ddof=1) / SIG2; lo = np.var(Z1[l1 > med], ddof=1) / SIG2
    print(f"  hc=1 split: short-l {sh:.3f}  long-l {lo:.3f}")
    return rows, pooled3, (sh, lo), disagree

paths = sys.argv[1:4]
labels = ['1e6', '1e7', '1e8']
res = {}
for lab, path in zip(labels, paths):
    res[lab] = report(lab, path)

print("\n# POST-HOC VERDICT (binning by genuine cycle count hc)")
for lab in ['1e7', '1e8']:
    rows, pooled3, (sh, lo), dis = res[lab]
    c1 = 0.40 <= rows[1][1] <= 0.80 and 0.40 <= rows[2][1] <= 0.80
    c3 = rows[3][1] >= 1.2 and pooled3 >= 1.2
    print(f"{lab}: hc1={rows[1][1]:.3f} hc2={rows[2][1]:.3f} hc3={rows[3][1]:.3f} hc>=3={pooled3:.3f} "
          f"two-level={'HOLDS' if (c1 and c3) else 'does NOT hold'}; long<short={lo<sh}")
h1s = [res[l][0][1][1] for l in labels]
print(f"hc=1 across decades: {[round(x,3) for x in h1s]} (spread {max(h1s)-min(h1s):.3f})")
print(f"proxy-vs-genuine disagreement: {[round(res[l][3]*100,1) for l in labels]} %")
