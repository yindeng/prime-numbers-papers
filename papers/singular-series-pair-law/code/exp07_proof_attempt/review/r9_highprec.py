"""High-precision cross-check of the prime sums entering K (mpmath primezeta; no sieve)."""
import mpmath as mp, json
mp.mp.dps = 90
small = [p for p in range(2, 60) if all(p % q for q in range(2, p))]
P0 = small[-1]
NN = 45
tailP = {n: mp.primezeta(n) - sum(mp.mpf(p) ** (-n) for p in small) for n in range(2, NN + 1)}
# Pi2 = prod_{p>=5} (1-1/(p-2)^2)
lnPi = sum(mp.log(1 - mp.mpf(1) / (p - 2) ** 2) for p in small if p >= 5)
lnPi += -sum((mp.mpf(3) ** n + 1 - 2 * mp.mpf(2) ** n) / n * tailP[n] for n in range(2, NN + 1))
Pi2 = mp.e ** lnPi
# C2
lnC = sum(mp.log(1 - mp.mpf(1) / (p - 1) ** 2) for p in small if p >= 3)
lnC += -sum((mp.mpf(2) ** n - 2) / n * tailP[n] for n in range(2, NN + 1))   # ln(1-2x) - 2 ln(1-x)
C2 = mp.e ** lnC
# S2 = sum_{p>=3} ln^2 p/(p-1)^2 ;  ln^2p/(p-1)^2 = sum_{n>=2} (n-1) ln^2 p p^-n
mp.mp.dps = 60
d2 = {n: mp.diff(mp.primezeta, n, 2) - sum(mp.log(p) ** 2 * mp.mpf(p) ** (-n) for p in small) for n in range(2, 30)}
S2 = sum(mp.log(p) ** 2 / (mp.mpf(p) - 1) ** 2 for p in small if p >= 3) + sum((n - 1) * d2[n] for n in range(2, 30))
mp.mp.dps = 30
g = mp.euler; g1 = mp.stieltjes(1); z2 = mp.zeta(0, derivative=2); ln2 = mp.log(2)
lin = [mp.log(2 * mp.pi), 2 * g, ln2, mp.mpf(-1)]
e2 = sum(lin[i] * lin[j] for i in range(4) for j in range(i + 1, 4))
K0 = 1 - z2 + g * g - 2 * g1 - mp.mpf(3) / 2 * ln2 ** 2 - 3 * S2 + e2
Kc = 4 * C2 * mp.log(3) * Pi2
print("C2  =", mp.nstr(C2, 22)); print("Pi2 =", mp.nstr(Pi2, 22)); print("S2  =", mp.nstr(S2, 22))
print("K0 =", mp.nstr(K0, 18), " Kcusp =", mp.nstr(Kc, 18), " K =", mp.nstr(K0 + Kc, 18))
print("Q_0 const = -K0/S =", mp.nstr(-K0 / (2 * C2), 18), "  Q_2 = -ln3*Pi2 =", mp.nstr(-mp.log(3) * Pi2, 18))
c = json.load(open("consts.json")); print("sieve-based (X=%g): C2 %.16f Pi2 %.16f S2 %.16f K %.12f" % (c["X"], c["C2"], c["Pi2"], c["S2"], c["K"]))
