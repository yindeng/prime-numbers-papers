"""Exp 197: exp 173's no-fit formula with each count centred on its exact conditional mean given which primes divide the
shift (Goldbach: N; pairs: t), instead of the unconditional K S(N).

Count H(n) = sum_p w_p Lambda(m_p), fixed slots p = odd prime powers with weights w_p = Lambda(p) (actual), varying m_p = n - p
(Goldbach half-sum, p < n/2) or n + p (pairs, p in (alpha n, beta n]). HL model for the varying slots given the set of primes
dividing n (n even; for l not dividing n, n's residue mod l uniform over the l - 1 nonzero classes):
  per-slot mean    mu_p = S(n) (l0-1)/(l0-2) if l0 (= p's prime) does not divide n, 0 if it does   [S(n) = 2 C2 prod_{l|n}(l-1)/(l-2)]
  pair ratio       E[lam lam] / (mu_p mu_q) = prod_l r_l with r_l = 1 if l | n or l in {l0(p), l0(q)}; otherwise
                   l = 3: 2 if 3 | d else 0;  l >= 5: (l-1)/(l-2) if l | d else (l-3)(l-1)/(l-2)^2,   d = q - p
  diagonal         E[lam^2] = mu_p log m.
Centred error e = H - sum_p w_p mu_p; model <e^2> = sum w^2 (mu log m - mu^2) + sum_{p != q} w w mu mu (ratio - 1), exact per n
(no cross or constant term). G'(d) = prod_{l >= 5} r_l(d) by table (C5 * H5(d), H5 multiplicative, C5 with an analytic tail),
l | n removed per n; own-prime factors divided out per slot (c'(p) = 1/r_{l0}(non-divisor) for l0 >= 5); l = 3 by splitting
the slots by residue mod 3 (powers of 3 handled directly); pairs of powers of one prime l >= 5 corrected directly.
D_c = (model - meas)/diag_c, diag_c = sum w^2 mu log m."""
import math
import numpy as np
from primelab.shifted import fftcorr_auto, Lmax
from primelab.sieve import primes_upto

class Tables:
    def __init__(self, st, D):
        """st: primelab.shifted.Setup (lam, PV, PW, C2); D: largest difference q - p needed."""
        self.st = st; self.D = D
        ps = primes_upto(D); self.ps = ps
        H5 = np.ones(D + 1)
        for l in ps[ps >= 5]:
            l = int(l); H5[::l] *= (l - 2) / (l - 3)
        logC = sum(math.log((l - 3) * (l - 1) / (l - 2) ** 2) for l in map(int, ps[ps >= 5]))
        logC += -1.0 / (D * math.log(D))                     # tail prod_{l > D} (1 - 1/(l-2)^2) ~ exp(-sum 1/l^2)
        self.C5 = math.exp(logC); self.H5 = H5
        own = st.PV.copy()                                   # own prime of each odd prime power
        for l in map(int, ps[ps >= 3]):
            if l * l > st.PV[-1]: break
            q = l * l
            while q <= st.PV[-1]:
                i = np.searchsorted(st.PV, q)
                if i < len(st.PV) and st.PV[i] == q: own[i] = l
                q *= l
        self.own = own

def S_of(st, n):
    return float(st.Sg[n]) if n < len(st.Sg) else None

def cent(T, n, kind, alpha=0.0, beta=0.5):
    """centred measured e^2 and model <e^2> at one even n. kind 'G' (Goldbach half-sum) or 'P' (pairs, fixed in (alpha n, beta n])."""
    st = T.st
    assert n % 2 == 0
    if kind == 'G':
        L = Lmax(n, 1.0, 'sum'); i0, i1 = 0, np.searchsorted(st.PV, L, 'right')
    else:
        lo, hi = int(math.floor(alpha * n)), int(math.floor(beta * n))
        i0, i1 = np.searchsorted(st.PV, lo, 'right'), np.searchsorted(st.PV, hi, 'right')
    P, w, l0 = st.PV[i0:i1], st.PW[i0:i1], T.own[i0:i1]
    m = n - P if kind == 'G' else n + P
    Sn = S_of(st, n)
    # primes dividing n (odd)
    divs = []; x = n
    while x % 2 == 0: x //= 2
    for l in map(int, T.ps):
        if l * l > x: break
        if x % l == 0:
            divs.append(l)
            while x % l == 0: x //= l
    if x > 1: divs.append(x)
    divs = set(divs)
    dvd = np.array([int(l) in divs for l in l0])
    mu = np.where(dvd, 0.0, Sn * (l0 - 1.0) / (l0 - 2.0))
    lm = np.log(m.astype(float)); lam = st.lam[m]
    H = float((w * lam).sum()); M = float((w * mu).sum())
    meas = (H - M) ** 2
    diag_c = float((w * w * mu * lm).sum())
    diag_part = diag_c - float((w * w * mu * mu).sum())
    # G'(d), d = 0..dmax, with l | n (l >= 5) set to 1
    dmax = int(P[-1] - P[0])
    G = T.C5 * T.H5[:dmax + 1].copy()
    for l in divs:
        if l >= 5 and l <= max(dmax, 5):
            a = (l - 3) * (l - 1) / (l - 2) ** 2
            G /= a; G[::l] *= (l - 3) / (l - 2)
        elif l >= 5:
            G /= (l - 3) * (l - 1) / (l - 2) ** 2
    with np.errstate(divide="ignore"):
        cp = np.where((l0 >= 5) & ~dvd, (l0 - 2.0) ** 2 / ((l0 - 3.0) * (l0 - 1.0)), 1.0)
    u = w * mu * cp
    y0 = int(P[0]); pos = P - y0
    three = l0 == 3
    def offsum(mask, weight=1.0):
        B = np.zeros(dmax + 1); B[pos[mask]] = u[mask]; A = fftcorr_auto(B)
        return weight * 2.0 * float((A[1:] * G[1:]).sum())
    if 3 in divs:
        off = offsum(np.ones(len(P), bool))                      # powers of 3 have mu = 0 here
    else:
        r3 = P % 3
        off = offsum(~three & (r3 == 1), 2.0) + offsum(~three & (r3 == 2), 2.0)
        for i in np.nonzero(three & (mu > 0))[0]:               # pairs with a power of 3: l = 3 factor is 1
            j = np.arange(len(P)) != i
            # count each unordered pair once: (power of 3, other) and (power of 3, power of 3 with larger index)
            oth = j & ~three
            off += 2.0 * u[i] * float((u[oth] * G[np.abs(P[oth] - P[i])]).sum())
            later = three & (np.arange(len(P)) > i) & (mu > 0)
            off += 2.0 * u[i] * float((u[later] * G[np.abs(P[later] - P[i])]).sum())
    # pairs of powers of one prime l >= 5 (l not dividing n): true factor at l is 1, not cp cp r_l(divisor)
    for l in np.unique(l0[(l0 >= 5) & ~dvd]):
        idx = np.nonzero((l0 == l) & ~dvd)[0]
        if len(idx) < 2: continue
        l = float(l); rdiv = (l - 1) / (l - 2)
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                i, j = idx[a], idx[b]; d = abs(int(P[j] - P[i]))
                if 3 in divs: t3 = 1.0
                else: t3 = 2.0 if d % 3 == 0 else 0.0
                base = w[i] * w[j] * mu[i] * mu[j] * t3 * G[d]
                off += 2.0 * base * (1.0 / rdiv - cp[i] * cp[j])
    sub = M * M - float(((w * mu) ** 2).sum())
    model = diag_part + off - sub
    return dict(meas=meas, model=model, diag=diag_c, H=H, M=M, Sn=Sn)
