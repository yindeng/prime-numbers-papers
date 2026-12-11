"""(a) Brute-force test of Lemma md:lem:local and Corollary md:cor:reduction (exact rational arithmetic)."""
from fractions import Fraction as Fr
from common import *

bad = 0
cnt = 0
ds = [2, 4, 6, 8, 10, 12, 14, 18, 20, 30, 42, 66, 70, 90, 210, 2 * 3 * 5 * 7 * 11, 2 * 49, 2 * 9, 2 * 25, 46, 2 * 101]
ps = [int(p) for p in primes_upto(120)]
for d in ds:
    delta = d // 2
    for p in ps:
        tot = Fr(0)
        for h in range(-2 * p - 3, 2 * p + 4):
            gn = gamma_nu(p, d, h)
            # (i)-(iii): the case formulas
            cnt += 1; bad += gn != gamma_formula(p, d, h)
            # 0 <= gamma_p <= p
            cnt += 1; bad += not (0 <= gn <= p)
            if 0 <= h < p:
                tot += gn
            if p == 2:
                cnt += 1; bad += gn != (2 if h % 2 == 0 else 0)
            else:
                # (iv): gamma_p(2h') = g_p(h') of (rs:gp) with delta = d/2
                cnt += 1; bad += gamma_nu(p, d, 2 * h) != g_reduced(p, delta, h)
        # mean value: sum_{c mod p} gamma_p(c) = p
        cnt += 1; bad += tot != p
        # model factors
        for x in (0, d, -d):
            gx = gamma_nu(p, d, x)
            gbx = (p - gx) / (p - 1)
            cnt += 1; bad += not (gbx >= 0)
            if p == 2:
                cnt += 1; bad += not (gx == 2 and gbx == 0)
                for h in range(-6, 7):
                    Mp = gx if (h - x) % 2 == 0 else gbx
                    cnt += 1; bad += Mp != (2 if h % 2 == 0 else 0)
            else:
                xr = x // 2
                gr = g_reduced(p, delta, xr)
                gbr = (p - gr) / (p - 1)
                cnt += 1; bad += not (gx == gr and gbx == gbr)
                for hp in range(-p - 2, p + 3):
                    Mfull = gx if (2 * hp - x) % p == 0 else gbx
                    Mred = gr if (hp - xr) % p == 0 else gbr
                    cnt += 1; bad += Mfull != Mred
            # closed forms for gamma_p at the cusps used in Lemma md:lem:Z
            if p == 2:
                want = Fr(2)
            elif d % p == 0:
                want = Fr(p, p - 1)
            elif x == 0:
                want = Fr(p, p - 2)
            else:
                want = Fr(p * (p - 3), (p - 2) ** 2)
            cnt += 1; bad += gx != want
print("local factor lemma: %d exact checks, %d failures" % (cnt, bad))

# truncated products: s_D(2h') = 2 s(h'), s_D(odd) = 0, M^D_x(2h') = 2 M_{x/2}(h'), M^D_x(odd) = 0
def sD(d, h, y):
    r = Fr(1)
    for p in primes_upto(y):
        r *= gamma_nu(int(p), d, h)
    return r
def sred(delta, h, y):
    r = Fr(1)
    for p in primes_upto(y)[1:]:
        r *= g_reduced(int(p), delta, h)
    return r
def MD(d, x, h, y):
    r = Fr(1)
    for p in primes_upto(y):
        p = int(p); g = gamma_nu(p, d, x)
        r *= g if (h - x) % p == 0 else (p - g) / (p - 1)
    return r
def Mred(delta, x, h, y):
    r = Fr(1)
    for p in primes_upto(y)[1:]:
        p = int(p); g = g_reduced(p, delta, x)
        r *= g if (h - x) % p == 0 else (p - g) / (p - 1)
    return r

bad2 = cnt2 = 0
y = 60
for d in [2, 4, 6, 10, 12, 30, 70]:
    delta = d // 2
    for hp in range(-40, 41):
        cnt2 += 1; bad2 += sD(d, 2 * hp, y) != 2 * sred(delta, hp, y)
        cnt2 += 1; bad2 += sD(d, 2 * hp + 1, y) != 0
        for x in (0, d, -d):
            cnt2 += 1; bad2 += MD(d, x, 2 * hp, y) != 2 * Mred(delta, x // 2, hp, y)
            cnt2 += 1; bad2 += MD(d, x, 2 * hp + 1, y) != 0
print("truncated products (y=%d): %d exact checks, %d failures" % (y, cnt2, bad2))

# the exact identity R_D(H) = 2 R(H/2) - 2 (Ev - Od) of Corollary mn:cor, with all products truncated at y
def w(H, h):
    return max(Fr(0), 1 - Fr(abs(h)) / H)
bad3 = cnt3 = 0
y = 40
for d in [2, 6, 10]:
    delta = d // 2
    for H in [Fr(31), Fr(75, 2), Fr(1234, 37), Fr(64), Fr(21, 2), Fr(7, 3)]:
        hs = range(-int(H) - 1, int(H) + 2)
        cus = (0, d, -d)
        RD = sum(w(H, h) * (sD(d, h, y) - 1) for h in hs if h not in cus and abs(h) < H)
        RD -= sum(w(H, h) * (MD(d, x, h, y) - 1) for x in cus for h in hs if h != x and abs(h) < H)
        H2 = H / 2
        hs2 = range(-int(H2) - 1, int(H2) + 2)
        cr = (0, delta, -delta)
        R = sum(w(H2, h) * (sred(delta, h, y) - 1) for h in hs2 if h not in cr and abs(h) < H2)
        R -= sum(w(H2, h) * (Mred(delta, x, h, y) - 1) for x in cr for h in hs2 if h != x and abs(h) < H2)
        Ev = sum(w(H, h) for h in hs if h % 2 == 0)
        Od = sum(w(H, h) for h in hs if h % 2)
        cnt3 += 1; bad3 += RD != 2 * R - 2 * (Ev - Od)
        cnt3 += 1; bad3 += not (abs(Ev - Od) <= 6 / H)
print("R_D(H) = 2R(H/2) - 2(Ev-Od), |Ev-Od| <= 6/H (y=%d): %d exact checks, %d failures" % (y, cnt3, bad3))
assert bad == 0 and bad2 == 0 and bad3 == 0
print("PASS")
