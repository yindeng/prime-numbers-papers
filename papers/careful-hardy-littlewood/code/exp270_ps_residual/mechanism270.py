"""Exp 270: direct check of the mod-3 mechanism (divisibility only).
On n = m^2 + j with j even, a_n = m(m^2 + 3j/2) + r with r = a_n - m(m^2+3j/2).
If 3 does not divide m, then a_n = m + r (mod 3); for r = 1 or 2 this makes
3 | a_n far more (or less) often than 1/3 of the time.
Usage: python3 mechanism270.py -> mechanism270_out.txt"""
import math
from collections import Counter

N = 10 ** 7
tab = Counter()
for n in range(4, N):
    k = math.isqrt(n)
    m = k + 1 if n - k * k > k else k          # nearest integer to sqrt(n) (review fix)
    j = n - m * m
    if j % 2:
        continue
    a = math.isqrt(n ** 3)
    r = a - m * (m * m + 3 * j // 2)
    if m % 3 == 0 or r < 0 or r > 5:
        continue
    tab[(r, m % 3, a % 3 == 0)] += 1
print("j even, 3 does not divide m; fraction of a_n divisible by 3, by r and m mod 3 (chance = 1/3):")
for r in range(6):
    for mm in (1, 2):
        y, n_ = tab[(r, mm, True)], tab[(r, mm, False)]
        if y + n_:
            print(f"  r={r} m={mm} mod 3: {y/(y+n_):.3f}  (n = {y+n_})")
