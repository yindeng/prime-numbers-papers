"""Exp 639 analysis.  Usage: ana639.py out.txt jlo jhi   (quarter decades of p)
Levy: sum log eps / sum l vs lambda; CLT: Var(Z), Z = (log eps - lambda l)/sqrt(l) for l >= 50, vs sigma^2 = 0.8618
(sigma639.txt) and 2 sigma^2 (palindrome doubling); Gauss–Kuzmin: share of partial quotients = k vs log2(1 + 1/(k(k+2)))."""
import sys, math, numpy as np
f = sys.argv[1]; jlo, jhi = int(sys.argv[2]), int(sys.argv[3])
lam = math.pi ** 2 / (12 * math.log(2)); sig2 = 0.8618
S = np.zeros(8); A = None; H = None
for l in open(f):
    a = l.split()
    if a[0] in 'SAZ' and len(a[0]) == 1 and jlo <= int(a[1]) < jhi:
        v = np.array([float(x) for x in a[2:]])
        if a[0] == 'S': S += v
        elif a[0] == 'A': A = v if A is None else A + v
        else: H = v if H is None else H + v
n, sl, sG, sD, sD2, nZ, sZ, sZ2 = S
mZ = sZ / nZ; vZ = sZ2 / nZ - mZ ** 2
leps = sD + lam * sl
print(f"quarter decades {jlo}..{jhi - 1}: primes {n:.0f}, mean period {sl / n:.1f}")
print(f"  Levy: sum log eps / sum l = {leps / sl:.6f}  (lambda {lam:.6f}; diff {leps / sl - lam:+.6f}); mean D = {sD / n:+.4f}")
print(f"  CLT (l >= 50, {nZ:.0f} primes): mean Z {mZ:+.4f}, Var Z {vZ:.4f}  = {vZ / sig2:.3f} sigma^2  (doubling would give 2.000)")
tot = A.sum(); print(f"  partial quotients: {tot:.0f}")
for k in (1, 2, 3, 4, 5, 10, 20, 50):
    gk = math.log2(1 + 1 / (k * (k + 2))); o = A[k - 1] / tot
    print(f"    a = {k:2d}: share {o:.6f}  Gauss–Kuzmin {gk:.6f}  rel {o / gk - 1:+.5f}  z {(o - gk) * tot / math.sqrt(tot * gk):+.1f}")
gt = math.log2(1 + 1 / 51); print(f"    a > 50: share {A[50] / tot:.6f}  GK {gt:.6f}  rel {A[50] / tot / gt - 1:+.5f}")
