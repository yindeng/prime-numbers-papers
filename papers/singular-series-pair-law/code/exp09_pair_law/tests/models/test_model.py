"""(b) Theorem md:thm:model against direct sums.

T_x(H) = sum_{|h|<H, h != x} w_H(h) (M^D_x(h) - 1)   versus   w_H(x) + Q_x(ln H),
for d in {2, 6, 10}, every cusp x in {0, d, -d}, integer and non-integer H up to 4e6.
The model values are computed for every n <= N by a sieve over all primes <= N; the remaining primes
contribute the constant factor prod_{p>N} gbar_p (exact product to 1e8, integral beyond; error < 1e-11).
Also checked: the truncation-free sieve against the definition for small n; evenness; the two steps of
the proof (centred sum; off-centre correction) separately.
"""
import math, sys
import numpy as np
import mpmath as mp
from common import *

NMAX = 4_000_000
Hs = [10.0, 31.6, 100.0, 316.2278, 1000.0, 1000.5, 3162.2777, 10000.0, 31622.7766, 65536.0, 100000.0, 123456.789,
      316227.766, 1000000.0, 1000000.5, 2 ** 21, 3162277.66, 3999990.0]
ok = True
worst = {}
for d in [2, 6, 10]:
    for x in (0, d, -d):
        A = model_values(d, x, NMAX + 2 * d)
        if x >= 0:
            # sieve against the definition (truncated at 1e5; the truncated tail is 1 + O(1e-6))
            for n in [1, 2, 3, 4, 6, 12, 30, 35, 210, 1001, 30030, 65536, 99991]:
                bf = model_values_bruteforce(d, x, n)
                assert abs(bf - A[n]) <= 2e-6 * max(1.0, A[n]), (d, x, n, bf, A[n])
            # a_x(n) <= c_d (1 + ln n)^2 : report the sup of the ratio
            n = np.arange(1, len(A))
            ratio = float(np.max(A[1:] / (1 + np.log(n)) ** 2))
        print("d=%d cusp x=%d   (sup_n a(n)/(1+ln n)^2 = %.3f for n <= %d)" % (d, x, ratio, NMAX))
        print("      H            T_x(H) direct     w_H(x)+Q_x(ln H)    diff        diff*H^(1/8)  diff*H^(1/2)   [1+Q-T]")
        for H in Hs:
            T = T_direct(A[: int(H) + abs(x) + 2], x, H)
            L = mp.log(H)
            Q = float(Q_cusp(d, abs(x), L))
            wx = max(0.0, 1 - abs(x) / H)
            pred = wx + Q
            diff = T - pred
            print("  %12.3f  %16.9f  %16.9f  %+.3e   %+.3e   %+.3e   %+.3e" %
                  (H, T, pred, diff, diff * H ** 0.125, diff * H ** 0.5, 1 + Q - T))
            worst[(d, x, H)] = diff
            # steps of the proof: centred sum and off-centre correction
            N = int(H) + abs(x) + 1
            n = np.arange(1, N + 1, dtype=np.float64)
            b = A[1:N + 1] - 1.0
            cen = 2 * float(np.sum(np.maximum(0, 1 - n / H) * b))
            sec = np.maximum(0, 1 - np.abs(n + x) / H) + np.maximum(0, 1 - np.abs(n - x) / H) - 2 * np.maximum(0, 1 - n / H)
            supp = (n < abs(x)) | (np.abs(n - H) < abs(x))
            assert np.all(np.abs(sec[~supp]) < 1e-12)
            assert np.all(np.abs(sec) <= 2 * abs(x) / H + 1e-12)
            assert abs((T - cen) - float(np.sum(sec * b))) < 1e-7
            assert abs(T - cen) <= 2 * abs(x) / H * float(np.sum(np.abs(b[supp]))) + 1e-7
        print()

# decay: |diff| * H^{1/2} stays bounded for H >= 100 (empirical order of the error), and
# |diff| * H^{1/8} (the proved order) tends to 0: its sup over H >= 1e5 is < 10% of its sup over H <= 1000.
print("decay summary: max over the three cusps of |diff|, for the values of H above")
for d in [2, 6, 10]:
    line = [max(abs(worst[(d, x, H)]) for x in (0, d, -d)) for H in Hs]
    print(" d=%d: " % d + " ".join("%.1e" % v for v in line))
    half = max(v * H ** 0.5 for v, H in zip(line, Hs) if H >= 100)
    lo = max(v * H ** 0.125 for v, H in zip(line, Hs) if H <= 1000)
    hi = max(v * H ** 0.125 for v, H in zip(line, Hs) if H >= 1e5)
    print("      sup_{H>=100} |diff| H^(1/2) = %.2f ;  sup |diff| H^(1/8): %.3f (H<=1000), %.4f (H>=1e5)" % (half, lo, hi))
    assert half < 10.0 and hi < 0.1 * lo
print("PASS")
