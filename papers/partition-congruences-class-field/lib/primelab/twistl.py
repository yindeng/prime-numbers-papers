"""lib twistl: central values of quadratic twists of an elliptic curve, moved from exp718 lval718.py (exp719).
The functions are the loop body of lval718.py unchanged, split into functions:
read_ap(file) reads 'p a_p' lines (lib ecap output);
an_from_ap(P, bad) -> numpy a_n (n <= max p) by multiplicativity (a_{p^k} = a_p^k at bad p);
central_twist(an, cond, N) -> L(E x chi_{-N}, 1) * sqrt(N) for squarefree N = 3 mod 4 coprime to cond with root number
+1, via 2 sum a_n chi(n)/n exp(-2 pi n/sqrt(cond N^2)), cut at exp(-40); None when more a_n are needed."""
import math, numpy as np
def read_ap(fn):
    P = {}
    for line in open(fn):
        p, a = map(int, line.split()); P[p] = a
    return P
def an_from_ap(P, bad):
    X = max(P); spf = np.zeros(X + 1, dtype=np.int64)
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
    return an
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
def central_twist(an, cond, N):
    X = len(an) - 1; c = 2 * math.pi / math.sqrt(cond * N * N); K = int(40 / c) + 1
    if K > X: return None
    n = np.arange(1, K + 1); tab = np.array([jacobi(r, N) for r in range(N)], dtype=np.float64)
    return 2 * np.sum(an[1:K + 1] * tab[n % N] / n * np.exp(-c * n)) * math.sqrt(N)
