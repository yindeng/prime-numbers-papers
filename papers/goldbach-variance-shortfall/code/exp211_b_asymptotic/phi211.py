"""Exp 211: one-dimensional reduction of exp 207's B (fully random near pair; exp 207: equal to B to printed digits).
num_R = sum_{d<e} F(d, e) w_R(d + e) ~ sum_{t >= 1} Phi(t) Omega_R(t), with e = d + 2t,
  Phi(t) = mean over d of F(d, d + 2t)       (only modes constant along e - d survive the d-sum; the rest are corner terms)
  Omega_R(t) = sum_{u >= 1} w_R(4u + 2t),   w_R(s) = #{odd x >= 1: N1 <= 2x + s < N2, region R}.
Phi(t) is a combination of multiplicative functions of t: for shape {0, d, d + 2t, 2d + 2t} averaged over d mod l,
  4 slots (small l <= z, and P4 at l > z): l ∤ t: [2 s(2,4) + s(3,4) + (l-3) s(4,4)] / l ; l | t: [s(1,4) + (l-1) s(3,4)] / l
  P3a {0, d, d+2t}:   l ∤ t: [2 s(2,3) + (l-2) s(3,3)] / l ; l | t: [s(1,3) + (l-1) s(2,3)] / l
  P3b {0, d, 2d+2t}:  l ∤ t: [3 s(2,3) + (l-3) s(3,3)] / l ; l | t: [s(1,3) + (l-1) s(3,3)] / l
  P2: mean 1 at every l > z.
Phi(t) = 16 Sig2s (Sig2L - 1) - 16 Pi_s(t) [Pi_4(t) - Pi_3a(t) - Pi_3b(t) + 1]; each product is written as its mean times
(g(t) / gbar), g(t) = prod_{l | t} A_yes / A_no, gbar = prod_l (1 - 1/l + (A_yes / A_no) / l). All products stop at the SAME
prime L = 1e8 with no tail estimate, and the constant is each product's own mean (so Phi has mean exactly 0 in the truncated
model). Primes above L change F only at O(1/l^3): at O(1/l^2) the four terms and S2 m173 cancel (exp 211 note).
Usage: python3 phi211.py N1 N2 Z [diag]   (diag defaults to exp 210's value for the band if its npz exists)"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab.sieve import primes_upto

def s(l, nu, n): return (1 - nu / l) / (1 - 1 / l) ** n
LPR = None
def lprimes():
    global LPR
    if LPR is None: LPR = primes_upto(10 ** 8)[1:].astype(float)   # odd primes
    return LPR

def local(l, kind):
    """(A_no, A_yes) for one prime (vectorised in l). Kinds '4', '3a', '3b': diagonal profile (shape {0, d, d+2t, 2d+2t}
    averaged over d, l | t or not); kinds 'e4', 'e3': e-profile (shape {0, d, e, d+e} averaged over d, l | e or not; P3a and
    P3b have the same average)."""
    if kind == 'e4': return (s(l, 2, 4) + 2 * s(l, 3, 4) + (l - 3) * s(l, 4, 4)) / l, (s(l, 1, 4) + (l - 1) * s(l, 2, 4)) / l
    if kind == 'e3': return (2 * s(l, 2, 3) + (l - 2) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 2, 3)) / l
    if kind == '4': return (2 * s(l, 2, 4) + s(l, 3, 4) + (l - 3) * s(l, 4, 4)) / l, (s(l, 1, 4) + (l - 1) * s(l, 3, 4)) / l
    if kind == '3a': return (2 * s(l, 2, 3) + (l - 2) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 2, 3)) / l
    if kind == '3b': return (3 * s(l, 2, 3) + (l - 3) * s(l, 3, 3)) / l, (s(l, 1, 3) + (l - 1) * s(l, 3, 3)) / l
    raise ValueError

def logmean(kinds_small, kind_large, z):
    """log of the exact mean over t of Pi_s(t) Pi_X(t) and log gbar (mean of g); products over odd primes, tail by 1/l^2."""
    L = lprimes(); sm = L[L <= z]; lg = L[L > z]
    lm, lgb = 0.0, 0.0
    for ls, kind in ((sm, kinds_small), (lg, kind_large)):
        if kind is None or len(ls) == 0: continue
        a0, a1 = local(ls, kind)
        mean_l = a0 * (1 - 1 / ls) + a1 / ls
        lm += np.log(mean_l).sum(); lgb += np.log1p((a1 / a0 - 1) / ls).sum()
    return lm, lgb

def gtab(T, z, kind_small, kind_large):
    g = np.ones(T + 1)
    for l in primes_upto(T)[1:]:
        l = int(l); kind = kind_small if l <= z else kind_large
        if kind is None: continue
        a0, a1 = local(float(l), kind); g[::l] *= a1 / a0
    return g

def sig2(z):
    L = lprimes(); f = lambda l: (s(l, 1, 2) ** 2 + (l - 1) * s(l, 2, 2) ** 2) / l
    sm = L[L <= z]; lg = L[L > z]; l = lg[-1]
    t = float(np.log(f(l)) * l * l) / (l * math.log(l))
    return math.exp(np.log(f(sm)).sum()), math.exp(np.log(f(lg)).sum() + t)

def Phi(T, z, prof='diag'):
    S2s, S2L = sig2(z); out = np.zeros(T + 1)
    sk = '4' if prof == 'diag' else 'e4'
    kinds = (('4', -1), ('3a', +1), ('3b', +1), (None, -1)) if prof == 'diag' else (('e4', -1), ('e3', +1), ('e3', +1), (None, -1))
    gs = gtab(T, z, sk, None)
    for kind, sign in kinds:
        lm, lgb = logmean(sk, kind, z)
        g = gs * (gtab(T, z, None, kind) if kind else 1.0)
        out += sign * 16 * math.exp(lm - lgb) * g - sign * 16 * math.exp(lm)   # each product minus its exact mean
    out[0] = 0.0
    return out, (S2s, S2L)

def wtab(N1, N2, region):
    s_ = np.arange(0, N2 + 1, 2, dtype=np.int64)          # even s
    lo = np.maximum((N1 - s_ + 1) // 2, 1); hi = (N2 - 1 - s_) // 2
    if region == 'UP': lo = np.maximum(lo, (3 * s_ + 3) // 4)        # 4x >= 3s
    if region == 'LOW': hi = np.minimum(hi, (3 * s_ - 1) // 4)       # 4x < 3s
    lo = lo + (lo % 2 == 0); hi = hi - (hi % 2 == 0)
    return np.where(hi >= lo, (hi - lo) // 2 + 1, 0).astype(float)    # index s/2

def Omega(N1, N2, region):
    w = wtab(N1, N2, region); T = N2 // 2
    # Omega(t) = sum_{u >= 1} w(4u + 2t): index of s/2 is 2u + t
    Om = np.zeros(T + 1)
    for par in (0, 1):
        idx = np.arange(par, len(w), 2); c = np.cumsum(w[idx][::-1])[::-1]   # c[k] = sum_{i >= k} w[idx[i]]
        t = np.arange(0, T + 1); m = t[(t % 2) == par]                       # need indices 2u + t, u >= 1 -> idx >= t + 2
        k = (m + 2 - par) // 2
        Om[m] = np.where(k < len(c), c[np.minimum(k, len(c) - 1)], 0.0)
    return Om

def Lam(N1, N2, region):
    """Lambda(e) = sum over even d, 0 < d < e, of w(d + e); index e/2 (e even)."""
    w = wtab(N1, N2, region); E = N2 // 2; out = np.zeros(E + 1)
    # e = 2v, d = 2u, 1 <= u < v: s/2 = u + v ranges over v+1 .. 2v-1
    c = np.concatenate([[0.0], np.cumsum(w)])          # c[k] = sum_{i < k} w[i]
    v = np.arange(E + 1); lo = v + 1; hi = np.minimum(2 * v - 1, len(w) - 1)
    out = np.where(hi >= lo, c[np.minimum(hi + 1, len(c) - 1)] - c[np.minimum(lo, len(c) - 1)], 0.0)
    return out

if __name__ == '__main__':
    N1, N2, z = int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3])
    T = N2 // 2; ph, (S2s, S2L) = Phi(T, z)
    if len(sys.argv) > 4: dg = float(sys.argv[4])
    else:   # exp 210's saved diag only if its band matches (review fix); otherwise the diag must be given
        tags = {(10 ** 6, 2 * 10 ** 6): 'r1', (4 * 10 ** 6, 8 * 10 ** 6): 'r2', (10 ** 7, 2 * 10 ** 7): 'r3'}
        f = os.path.join(HERE, f'../exp210_b_zdepth/run210_{tags.get((N1, N2), "none")}_z{z}.npz')
        if not os.path.exists(f): sys.exit(f'no saved diag for N in [{N1}, {N2}), z = {z}: pass it as the 4th argument')
        r = np.load(f); assert (int(r['N1']), int(r['N2']), int(r['z'])) == (N1, N2, z); dg = float(r['diag'])
    print(f'N in [{N1}, {N2}), z = {z}: Sig2s {S2s:.6f} Sig2L {S2L:.8f}; mean of Phi over t <= T: {ph[1:].mean():+.3e}')
    ps, _ = Phi(T, z, 'e')
    print(f'  mean of Psi over e/2 <= T: {ps[1:].mean():+.3e}')
    for R in ('TOTAL', 'UP', 'LOW'):
        Om = Omega(N1, N2, R); n1 = float((ph * Om).sum()); n2 = float((ps * Lam(N1, N2, R)).sum())
        print(f'  {R:5s}: diag-profile {2 * n1 / dg:+.5f}  e-profile {2 * n2 / dg:+.5f}  B = {2 * (n1 + n2) / dg:+.5f}')
