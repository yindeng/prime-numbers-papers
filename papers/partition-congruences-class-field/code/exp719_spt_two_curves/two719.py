"""Exp 719: a(N) = 12 spt(n) + (24n - 1) p(n) mod l against the central values of the twists of the two rational curves
that span exp 716's newspace for l = 41, 43, 61, 73.
usage: two719.py APF APG l NMAX BINDIR   (APF, APG: lib ecap output for the two curves)
prints N, r_f(N), r_g(N), a(N) mod l for squarefree N = 23 mod 24, l not dividing N, ((-N)/l) = -1, N <= NMAX,
stopping when a_n run out; r = L(E x chi_{-N}, 1) sqrt(N) (lib twistl, conductor 6l, root number +1)."""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line, twistl as T
apf, apg, l, N1, B = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
anf = T.an_from_ap(T.read_ap(apf), {2, 3, l}); ang = T.an_from_ap(T.read_ap(apg), {2, 3, l})
s = np.fromfile(f'{B}/spt{l}.bin', np.uint8).astype(np.int64); p = np.fromfile(f'{B}/p{l}.bin', np.uint8).astype(np.int64)
print(provenance_line()); print(f"# two719 l={l}")
for N in range(23, N1 + 1, 24):
    if N % l == 0 or not T.sqfree(N) or T.jacobi(-N % l, l) != -1: continue
    rf = T.central_twist(anf, 6 * l, N); rg = T.central_twist(ang, 6 * l, N)
    if rf is None or rg is None: print(f"# stop at N={N}"); break
    k = (N + 1) // 24
    print(N, f"{rf:.10f}", f"{rg:.10f}", int((12 * s[k] + (N % l) * p[k]) % l), flush=True)
