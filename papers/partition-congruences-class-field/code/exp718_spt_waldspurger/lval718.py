"""Exp 718: central values of quadratic twists of E_l and a(N) = 12 spt(n) + (24n - 1) p(n) mod l, N = 24n - 1.
usage: lval718.py AP_FILE l NMIN NMAX BINDIR
For squarefree N = 23 mod 24 in [NMIN, NMAX] with l not dividing N and ((-N)/l) = -1, prints N, r(N) = L(E_l x chi_{-N}, 1) sqrt(N)
and a(N) mod l. L is the smoothed series 2 sum a_n chi(n)/n exp(-2 pi n/sqrt(M)), M = 6 l N^2 (root number +1 for these N),
cut at exp(-40). a_n from the a_p in AP_FILE (ap718 output) by multiplicativity (a_{p^k} = a_p^k at p = 2, 3, l)."""
import math, os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
ap_file, l, N0, N1, binB = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
bad = {2, 3, l}; P = {}
for line in open(ap_file):
    p, a = map(int, line.split()); P[p] = a
X = max(P)
spf = np.zeros(X + 1, dtype=np.int64)
for p in sorted(P):
    m = spf[p::p]; m[m == 0] = p
apk = {}
def pp(p, k):
    if (p, k) in apk: return apk[(p, k)]
    v = 1 if k == 0 else P[p] if k == 1 else (P[p] ** k if p in bad else P[p] * pp(p, k - 1) - p * pp(p, k - 2))
    apk[(p, k)] = v; return v
an = np.zeros(X + 1, dtype=np.float64); an[1] = 1
for n in range(2, X + 1):
    p = int(spf[n]); m = n; k = 0
    while m % p == 0: m //= p; k += 1
    an[n] = an[m] * pp(p, k)
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def sqfree(N):
    d = 2
    while d * d <= N:
        if N % (d * d) == 0: return False
        d += 1
    return True
s = np.fromfile(f'{binB}/spt{l}.bin', np.uint8).astype(np.int64); pb = np.fromfile(f'{binB}/p{l}.bin', np.uint8).astype(np.int64)
nn = np.arange(1, X + 1)
print(provenance_line()); print(f"# lval718 l={l} a_p to {X} N in [{N0}, {N1}]")
for N in range(N0 + (23 - N0) % 24, N1 + 1, 24):
    if N % l == 0 or not sqfree(N) or jacobi(-N % l, l) != -1: continue
    c = 2 * math.pi / math.sqrt(6 * l * N * N); K = int(40 / c) + 1
    if K > X: print(f"# stop: N={N} needs a_n to {K}"); break
    tab = np.array([jacobi(r, N) for r in range(N)], dtype=np.float64); n = nn[:K]
    L = 2 * np.sum(an[1:K + 1] * tab[n % N] / n * np.exp(-c * n))
    k = (N + 1) // 24
    print(N, f"{L * math.sqrt(N):.10f}", int((12 * s[k] + (N % l) * pb[k]) % l), flush=True)
