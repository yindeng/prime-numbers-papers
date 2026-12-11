"""Origin: moved unchanged from exp197_exact_centring/cent197.py (exp 201); only this line is new.
Exp 197: exp 173's no-fit formula with each count centred on its exact conditional mean given which primes divide the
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

def _prep(T, n, kind, alpha=0.0, beta=0.5):
    """Per-n setup shared by cent and cent_profile (slots, conditional means, G table, own-prime factors)."""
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
    return dict(st=st, P=P, w=w, l0=l0, m=m, Sn=Sn, divs=divs, dvd=dvd, mu=mu, lm=lm, lam=lam, H=H, M=M, meas=meas,
                diag_c=diag_c, diag_part=diag_part, dmax=dmax, G=G, cp=cp, u=u)


def cent(T, n, kind, alpha=0.0, beta=0.5):
    """centred measured e^2 and model <e^2> at one even n. kind 'G' (Goldbach half-sum) or 'P' (pairs, fixed in (alpha n, beta n])."""
    q = _prep(T, n, kind, alpha, beta)
    st, P, w, l0, Sn, divs, dvd, mu = q['st'], q['P'], q['w'], q['l0'], q['Sn'], q['divs'], q['dvd'], q['mu']
    H, M, meas, diag_c, diag_part, dmax, G, cp, u = (q[k] for k in ('H', 'M', 'meas', 'diag_c', 'diag_part', 'dmax', 'G', 'cp', 'u'))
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


def cent_profile(T, n, kind, edges, alpha=0.0, beta=0.5):
    """New in exp 201. The off-diagonal of cent's centred measured square and of its model, split by the direct link
    d = |p - q| between the two fixed slots, binned by edges (bin b holds edges[b] < d <= edges[b+1]).
    Returns meas_off[b], model_off[b], and the diagonals meas_diag = sum e_p^2 (e = w(lambda - mu)) and model_diag
    (= cent's diag_part), with meas_diag + sum meas_off = cent's meas and model_diag + sum model_off = cent's model."""
    q = _prep(T, n, kind, alpha, beta)
    P, w, l0, divs, dvd, mu, lam, G, cp, u, dmax = (q[k] for k in ('P', 'w', 'l0', 'divs', 'dvd', 'mu', 'lam', 'G', 'cp', 'u', 'dmax'))
    pos = P - int(P[0]); three = l0 == 3
    def ac(vals, mask=None):
        B = np.zeros(dmax + 1)
        if mask is None: B[pos] = vals
        else: B[pos[mask]] = vals[mask]
        return fftcorr_auto(B)[:dmax + 1]
    e = w * (lam - mu)
    meas_d = 2.0 * ac(e)
    if 3 in divs:
        main = 2.0 * ac(u) * G
    else:
        r3 = P % 3
        main = 4.0 * G * (ac(u, ~three & (r3 == 1)) + ac(u, ~three & (r3 == 2))) + 2.0 * G * (ac(u) - ac(u, ~three))
    model_d = main - 2.0 * ac(w * mu)
    for l in np.unique(l0[(l0 >= 5) & ~dvd]):
        idx = np.nonzero((l0 == l) & ~dvd)[0]
        if len(idx) < 2: continue
        l = float(l); rdiv = (l - 1) / (l - 2)
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                i, j = idx[a], idx[b]; d = abs(int(P[j] - P[i]))
                t3 = 1.0 if 3 in divs else (2.0 if d % 3 == 0 else 0.0)
                model_d[d] += 2.0 * w[i] * w[j] * mu[i] * mu[j] * t3 * G[d] * (1.0 / rdiv - cp[i] * cp[j])
    meas_d[0] = model_d[0] = 0.0
    dd = np.arange(dmax + 1)
    b = np.searchsorted(np.asarray(edges), dd, side='left') - 1      # edges[b] < d <= edges[b+1]
    nb = len(edges) - 1; ok = (b >= 0) & (b < nb) & (dd > 0)
    mo = np.bincount(b[ok], weights=meas_d[ok], minlength=nb)
    mm = np.bincount(b[ok], weights=model_d[ok], minlength=nb)
    return dict(meas_off=mo, model_off=mm, meas_diag=float((e * e).sum()), model_diag=q['diag_part'], diag=q['diag_c'],
                meas=q['meas'], H=q['H'], M=q['M'], Sn=q['Sn'])


def _crossplan(dmax):
    import scipy.fft as sfft
    return sfft, sfft.next_fast_len(2 * (dmax + 1), real=True)


def cent_profile2(T, n, kind, edges, xedges, alpha=0.0, beta=0.5):
    """New in exp 203. cent_profile's off-diagonal split jointly by the direct link d (edges, as in cent_profile) and by
    the position of the LOWER slot of each pair, x = p/n, binned by xedges (band a holds xedges[a] <= p/n < xedges[a+1]).
    Pairs whose lower slot lies outside [xedges[0], xedges[-1]) are excluded from every term (fix of exp 203's PR review).
    With p < q: d = q - p and, for Goldbach, the crossed link e = n - p - q = n - 2p - d. Returns meas_off[a, b] and
    model_off[a, b]; summed over a they equal cent_profile's meas_off[b], model_off[b] (up to rounding), and the
    diagonals are cent_profile's. Same-prime corrections are grouped by prime once (same terms as cent_profile)."""
    q = _prep(T, n, kind, alpha, beta)
    P, w, l0, divs, dvd, mu, lam, G, cp, u, dmax = (q[k] for k in ('P', 'w', 'l0', 'divs', 'dvd', 'mu', 'lam', 'G', 'cp', 'u', 'dmax'))
    sfft, L = _crossplan(dmax)
    pos = P - int(P[0]); three = l0 == 3
    xe = np.asarray(xedges, float); na = len(xe) - 1
    band = np.searchsorted(xe, P / float(n), side='right') - 1          # xedges[a] <= p/n < xedges[a+1]
    def vec(vals, mask):
        B = np.zeros(dmax + 1)
        if mask is None: B[pos] = vals
        else: B[pos[mask]] = vals[mask]
        return B
    def cross(vals, mask=None):
        """C[a, d] = sum over slots i in band a (and mask), j (mask), x_j - x_i = d of vals_i vals_j, for d = 0..dmax."""
        Y = sfft.rfft(vec(vals, mask), L)
        out = np.zeros((na, dmax + 1))
        for a in range(na):
            m = band == a if mask is None else (band == a) & mask
            if not m.any(): continue
            X = sfft.rfft(vec(vals, m), L)
            out[a] = sfft.irfft(np.conj(X) * Y, L)[:dmax + 1]
        return out
    e = w * (lam - mu)
    meas_d = 2.0 * cross(e)
    if 3 in divs:
        main = 2.0 * cross(u) * G
    else:
        r3 = P % 3
        main = 4.0 * G * (cross(u, ~three & (r3 == 1)) + cross(u, ~three & (r3 == 2))) + 2.0 * G * (cross(u) - cross(u, ~three))
    model_d = main - 2.0 * cross(w * mu)
    # same-prime corrections: a group of >= 2 slots with own prime l always contains a proper power of l
    cand = np.unique(l0[(l0 >= 5) & ~dvd & (l0 != P)])
    for l in cand:
        idx = np.nonzero((l0 == l) & ~dvd)[0]
        if len(idx) < 2: continue
        l = float(l); rdiv = (l - 1) / (l - 2)
        for a in range(len(idx)):
            for b in range(a + 1, len(idx)):
                i, j = idx[a], idx[b]; d = abs(int(P[j] - P[i]))
                t3 = 1.0 if 3 in divs else (2.0 if d % 3 == 0 else 0.0)
                lo = i if P[i] < P[j] else j
                if not 0 <= band[lo] < na: continue           # lower slot outside xedges: excluded, as in the FFT terms
                model_d[band[lo], d] += 2.0 * w[i] * w[j] * mu[i] * mu[j] * t3 * G[d] * (1.0 / rdiv - cp[i] * cp[j])
    meas_d[:, 0] = model_d[:, 0] = 0.0
    dd = np.arange(dmax + 1)
    b = np.searchsorted(np.asarray(edges), dd, side='left') - 1
    nb = len(edges) - 1; ok = (b >= 0) & (b < nb) & (dd > 0)
    mo = np.array([np.bincount(b[ok], weights=meas_d[a][ok], minlength=nb) for a in range(na)])
    mm = np.array([np.bincount(b[ok], weights=model_d[a][ok], minlength=nb) for a in range(na)])
    return dict(meas_off=mo, model_off=mm, meas_diag=float((e * e).sum()), model_diag=q['diag_part'], diag=q['diag_c'],
                meas=q['meas'], H=q['H'], M=q['M'], Sn=q['Sn'])
