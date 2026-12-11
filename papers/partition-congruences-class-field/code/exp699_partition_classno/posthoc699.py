"""Exp 699 post hoc (not registered): split the l | h zero excess (class e = -1) by omega(N) and by N's size.
usage: posthoc699.py DUMP  (DUMP = ./pc699 200000 2000000 dump)"""
import sys, numpy as np
d = np.loadtxt(sys.argv[1], dtype=np.int64); n, h = d[:, 0], d[:, 1]; t = 24 * n - 1
X = int(t.max()) + 1
spf = np.zeros(X, dtype=np.int32)
for q in range(2, int(X ** 0.5) + 1):
    if spf[q] == 0: idx = np.arange(q * q, X, q); m = spf[idx] == 0; spf[idx[m]] = q
om = np.zeros(len(t), dtype=np.int64); r = t.copy()
while True:
    s = spf[r]; prime = (s == 0) & (r > 1); om += prime; r = np.where(prime, 1, r)
    act = r > 1
    if not act.any(): break
    om += act; r = np.where(act, r // np.maximum(s, 1), r)
def leg(a, l): return np.where(a % l == 0, 0, np.where(np.vectorize(lambda x: pow(int(x), (l - 1) // 2, l))(a % l) == 1, 1, -1))
for i, l in enumerate((5, 7, 13)):
    p = d[:, 2 + i]; e = leg(1 - 24 * n, l); m = e == -1; hd = h % l == 0
    print(f"l = {l}, e = -1: Z = l * zero share, split by omega(N) (number of prime factors)")
    for w in (1, 2, 3, 4):
        sel = m & (om == w) if w < 4 else m & (om >= 4)
        for lab, s2 in (("l|h ", sel & hd), ("l!|h", sel & ~hd)):
            c = s2.sum(); z = (p[s2] == 0).sum(); sh = z / c
            print(f"  omega {w}{'+' if w == 4 else ' '} {lab}: count {c:7d} Z {l*sh:.4f} se {l*np.sqrt(sh*(1-sh)/c):.4f}")
    print(f"  share of N with l | h: {hd[m].mean():.4f}")
