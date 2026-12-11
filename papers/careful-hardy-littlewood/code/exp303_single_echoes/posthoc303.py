"""Exp 303, post hoc (review): the squares' fixed contribution s + s(s-1) = D^2 is
inside N + 2P although it is part of the mean D, not of the noise.  Regrade with V' = N + 2P - D^2.
Also checks that every same-class square pair is counted as an echo pair (so that the subtraction is exact).
Usage: python3 posthoc303.py > posthoc303_out.txt"""
import math
import numpy as np
exec(open('grade303.py').read().split("norm = math.sqrt")[0])   # reuse the registered parsing (cells, D, V, Nn, S, Sc)
Vp = V - D ** 2
assert (Vp >= Nn - np.abs(D)).all()   # P >= s(s-1)/2: every same-class square pair is among the counted echo pairs
norm = math.sqrt(np.sum(D ** 2 / Vp)); Z = np.sum(D * S / Vp) / norm; T = np.sum((S - D) ** 2 / Vp)
print(f"registered V = N + 2P:      Z0 = {math.sqrt(np.sum(D**2/V)):.3f}, Z = {np.sum(D*S/V)/math.sqrt(np.sum(D**2/V)):.3f}, T = {np.sum((S-D)**2/V):.1f}")
print(f"corrected  V = N + 2P - D^2: Z0 = {norm:.3f}, Z = {Z:.3f}, T = {T:.1f} on 160 (99% range [121.3, 204.5]); without the echo mean: T = {np.sum(S**2/Vp):.1f}")
ev = np.array([a % 2 == 0 for j, a in cells]); r = np.corrcoef(S[ev] / np.sqrt(Vp[ev]), D[ev] / np.sqrt(Vp[ev]))[0, 1]
print(f"corr over even cells with V': {r:+.3f}")
