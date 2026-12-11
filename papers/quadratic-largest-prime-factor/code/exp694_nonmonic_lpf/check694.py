"""Exp 694: check lpf694 against sympy factorisation for n in [3, N]. usage: check694.py N (runs ./lpf694)."""
import sys, math, subprocess
from sympy import factorint
N = int(sys.argv[1])
for a, b, c in ((2, 0, 1), (1, 0, 5), (1, 0, 1), (3, 0, 1), (2, 2, 3)):
    H = {}; G = 0; M = {}
    for n in range(3, N + 1):
        f = a * n * n + b * n + c; P = max(factorint(f)); x = math.log(P) / math.log(n)
        k = min(max(int(x / 0.0005), 0), 4000); H[k] = H.get(k, 0) + 1
        if P > n:
            G += 1; m = f // P
            if m <= 2000: M[m] = M.get(m, 0) + 1
    ref = [f"H {k} {H[k]}" for k in sorted(H)] + [f"G {G}"] + [f"M {m} {M[m]}" for m in sorted(M)]
    out = subprocess.run(["./lpf694", str(a), str(b), str(c), "3", str(N)], capture_output=True, text=True).stdout.split("\n")[:-1]
    print(f"{a} n^2 + {b} n + {c}: n in [3, {N}]: {'identical' if out == ref else 'DIFFERENT'} ({len(ref)} lines, G = {G})")
