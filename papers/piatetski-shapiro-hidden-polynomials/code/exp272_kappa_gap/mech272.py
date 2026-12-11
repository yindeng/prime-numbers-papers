"""Exp 272: direct check of the q = 3 mechanism. For m = 3k, near n = (m + 1/3)^2 (t ~ 2m/3)
and n = (m - 1/3)^2 (t ~ -2m/3), how often does k = m/3 divide a_n = floor(n^{3/2})?
Compare with the chance rate 1/k. Usage: python3 mech272.py -> mech272_out.txt"""
import math
res = {}
for k in range(2000, 2400):
    m = 3 * k
    for sgn in (1, -1):
        c = sgn * 2 * k                     # t of the nearest integer to (m + sgn/3)^2
        hits = tot = 0
        rows = []
        for v in range(-60, 61):
            t = c + v
            n = m * m + t
            a = math.isqrt(n ** 3)
            tot += 1
            if a % k == 0:
                hits += 1
                rows.append(v)
        res.setdefault(sgn, []).append((hits, tot, rows))
for sgn in (1, -1):
    H = sum(h for h, _, _ in res[sgn]); T = sum(t for _, t, _ in res[sgn])
    from collections import Counter
    pos = Counter(v for _, _, rows in res[sgn] for v in rows)
    print(f"n near (m {'+' if sgn>0 else '-'} 1/3)^2, m = 3k, k in [2000,2400): k | a_n in {H} of {T} terms "
          f"({H/T:.3f}; chance ~ {1/2200:.5f}); offsets v = t - (+-2k) with hits in >= 90% of m: "
          f"{sorted(v for v, c in pos.items() if c >= 360)}")
