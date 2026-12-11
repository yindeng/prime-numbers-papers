"""Exp 699: check pc699's dump (n <= N) against direct reduced-form counts for h and sympy's npartitions for p(n). usage: check699.py N"""
import sys, subprocess
from sympy import partition as npartitions
N = int(sys.argv[1])
def h(D):
    c = 0; a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a) == 0:
                cc = (b * b + D) // (4 * a)
                if cc >= a and not (b < 0 and a == cc): c += 1
        a += 1
    return c
rows = [list(map(int, l.split())) for l in subprocess.run(["./pc699", "0", str(N), "dump"], capture_output=True, text=True).stdout.split("\n") if l]
bad = 0
for n, hh, a5, a7, a13 in rows:
    P = npartitions(n)
    if hh != h(24 * n - 1) or (P % 5, P % 7, P % 13) != (a5, a7, a13): bad += 1
print(f"n <= {N}: {len(rows)} squarefree N checked, {bad} mismatches")
