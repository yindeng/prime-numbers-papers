"""Exp 293: the Kubilius covariance K(h) = sum_p g_p(v_p(h)) and the finite-N law, fitted on development data.
Usage: python3 predict293.py FILE [FILE ...]   (omega293 outputs)"""
import sys, math, re
import numpy as np
def primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
PR = primes(10 ** 7)
C0 = float(np.sum(1.0 / (PR.astype(float) - 1) ** 2)) + 1.0 / (10 ** 7 * math.log(10 ** 7))   # tail ~ sum_{p>X} 1/p^2 ~ 1/(X log X)
def vp(h, p):
    v = 0
    while h % p == 0: h //= p; v += 1
    return v
def gplus(p, v):
    """g_p(v) + 1/(p-1)^2 = sum_{a,b>=1, min(a,b)<=v} p^-max(a,b)"""
    return sum((2 * m - 1) * p ** -m for m in range(1, v + 1)) + 2 * v * p ** -(v + 1) / (1 - 1 / p)
def K(h):
    k = -C0; x = h; p = 2
    while x > 1:
        if x % p == 0:
            v = vp(x, p); k += gplus(p, v); x //= p ** v
        p += 1
    return k
def read(files):
    D = {}
    for f in files:
        for l in open(f):
            m = re.match(r"N=(\d+) h=(\d+) cov=(\S+) lamcorr=(\S+)", l)
            if m: D[(int(m[1]), int(m[2]))] = (float(m[3]), float(m[4]))
    return D
if __name__ == '__main__':
    D = read(sys.argv[1:]); Ns = sorted({k[0] for k in D}); H = max(k[1] for k in D)
    print(f"C0 = sum_p 1/(p-1)^2 = {C0:.6f}")
    # fit cov = K(h) * (1 - a/L) + b/L  over all (N, h) in the development data
    X = []; y = []
    for (N, h), (c, _) in D.items():
        L = math.log(N); X.append([-K(h) / L, 1 / L]); y.append(c - K(h))
    X = np.array(X); y = np.array(y); (a, b), *_ = np.linalg.lstsq(X, y, rcond=None)
    print(f"fit over N in {Ns}, h <= {H}: cov = K(h)(1 - a/ln N) + b/ln N with a = {a:.4f}, b = {b:.4f}")
    for N in Ns:
        L = math.log(N); r = [D[(N, h)][0] - (K(h) * (1 - a / L) + b / L) for h in range(1, H + 1)]
        r0 = [D[(N, h)][0] - K(h) for h in range(1, H + 1)]
        print(f"  N={N:.0e}: rms residual raw K {np.sqrt(np.mean(np.square(r0))):.4f}, fitted law {np.sqrt(np.mean(np.square(r))):.4f}, max |res| {max(map(abs, r)):.4f}")
    for h in (1, 2, 3, 4, 6, 12, 24, 30, 60, 120, 128, 199):
        if h <= H: print(f"  h={h}: K={K(h):+.4f}  " + "  ".join(f"N={N:.0e}: {D[(N, h)][0]:+.4f}" for N in Ns))
