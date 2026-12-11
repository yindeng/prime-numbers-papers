"""exp 750 (post-review check): closed form and sign of the limiting constant C_k = lim(pi_k - li(x^{k+1}))
for k in (-1, -1/2), in the SAME shifted-li convention as pk750.c (li via the exponential integral with
the real offset li(2)=1.0451...). RH finite-part formula :

    C_k = li(2) + sum_{m>=1} mu(m)/m * log|zeta(-m k)|.

Reproduces the measured constants (2.884, 1.661, 0.638 at k=-0.90,-0.75,-0.60) and locates the sign change
of C_k inside the constant-offset regime. Needs mpmath + sympy. Usage: python3 signcheck750.py
"""
import mpmath as mp
from sympy import mobius
mp.mp.dps = 30

def Ck(k, M=400):
    s = mp.li(2)
    for m in range(1, M + 1):
        mm = int(mobius(m))
        if mm == 0:
            continue
        s += mm / mp.mpf(m) * mp.log(abs(mp.zeta(-m * k)))
    return s

if __name__ == "__main__":
    print("# C_k from the RH finite-part formula (shifted-li convention of pk750.c)")
    print("# measured in exp 750 (out750.txt, x=1e9): 2.884, 1.661, 0.638 at k=-0.90,-0.75,-0.60")
    for k in [-0.90, -0.75, -0.60, -0.58, -0.56, -0.55, -0.544, -0.53, -0.52, -0.51]:
        print(f"  C_{k:+.3f} = {float(Ck(k)):+.4f}")
    lo, hi = mp.mpf("-0.60"), mp.mpf("-0.51")
    for _ in range(60):
        mid = (lo + hi) / 2
        if Ck(mid) > 0:
            lo = mid
        else:
            hi = mid
    print(f"\n# C_k = 0 (lead-share sign change) at k* = {float((lo + hi) / 2):.5f}")
