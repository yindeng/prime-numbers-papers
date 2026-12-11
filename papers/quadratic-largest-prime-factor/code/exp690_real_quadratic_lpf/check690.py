"""Exp 690: check lpf690 against sympy factorisation for n in [3, N]. usage: check690.py N (runs ./lpf690)."""
import sys, math, subprocess
from sympy import factorint
N = int(sys.argv[1])
for b, c in ((0, 1), (1, 1), (0, -2), (1, -1)):
    H = {}; G = 0; M = {}
    for n in range(3, N + 1):
        f = n * n + b * n + c; P = max(factorint(f)); a = math.log(P) / math.log(n)
        k = min(max(int(a / 0.0005), 0), 4000); H[k] = H.get(k, 0) + 1
        if P > n:
            G += 1; m = f // P
            if m <= 2000: M[m] = M.get(m, 0) + 1
    ref = [f"H {k} {H[k]}" for k in sorted(H)] + [f"G {G}"] + [f"M {m} {M[m]}" for m in sorted(M)]
    out = subprocess.run(["./lpf690", str(b), str(c), "3", str(N)], capture_output=True, text=True).stdout.split("\n")[:-1]
    print(f"n^2 + {b} n + {c}: n in [3, {N}]: {'identical' if out == ref else 'DIFFERENT'} ({len(ref)} lines, G = {G})")
