"""Exp 190: split Goldbach-offset sums into labelled groups and the wobble into within-group and between-group pairs.
(primelab.labelsplit: moved unchanged from exp 190 split190.py for exp 192; only this line is new.)
Each integer p (fixed slot) carries a label l_p in {0..nl-1} and an offset c_p = step * l_p (step = 0: random labels, no offsets).
E = sum_a E_a, E_a = H_a - M_a, H_a = sum_{odd prime powers p < n/2, l_p = a} Lambda(p) Lambda(m_p), M_a = n_a S(n + c_a),
n_a = #{integers 1 <= p <= L with l_p = a}. E^2 = W + Bt, W = sum_a E_a^2 (pairs with equal labels), Bt = sum_{a != b} E_a E_b.
Model <E_a E_b> = [a = b] diag_a + off_ab - cross_ab - cross_ba + const_ab, the restriction of exp 173's formula with shifted targets
(primelab.offsets.one) to labels a, b:
  off_ab = sum_{i in a, j in b, i != j} w_i w_j S(m_i - m_j)   (S(0) -> log m for distinct fixed slots on one varying slot),
  cross_ab = n_b sum_{i in a} w_i X(|y_i + c_b|), y_i = p_i - c_i (sums) or -p_i - c_i (differences),   const_ab = n_a n_b Gamma(c_a - c_b).
Summed over a, b this is primelab.offsets.one's model (checked in check190.py)."""
import numpy as np
import scipy.fft as sfft
from primelab.shifted import Lmax

def labels190(step, nl, Ltop):
    """labels for integers 0..Ltop (index 0 unused); offsets c = step * label. Seeded default_rng([190, step, nl])."""
    if nl == 1: return np.zeros(Ltop + 1, np.int64)
    return np.random.default_rng([190, step, nl]).integers(0, nl, size=Ltop + 1).astype(np.int64)

_KF = {}
_GC = {}
def gamma_cached(st, k):
    key = (id(st), k)
    if key not in _GC: _GC[key] = st.G(k)
    return _GC[key]

def kernel_fft(st, nfft):
    """rfft of the circular kernel K[g mod nfft] = S(|g|) for |g| < nfft/2 (S(0) = 0); cached per (Setup, nfft)."""
    key = (id(st), nfft)
    if key not in _KF:
        g = np.arange(nfft); g = np.minimum(g, nfft - g); _KF[key] = sfft.rfft(st.Sg[g])
    return _KF[key]

def split(st, lab, step, nl, kind, n0):
    """(W_meas, Bt_meas, W_model, Bt_model, diag) at one n0."""
    L = Lmax(n0, 1.0, kind)
    li = lab[1:L + 1]; na = np.bincount(li, minlength=nl).astype(float)
    k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]
    lp = lab[P]; cp = step * lp
    mp = (n0 + cp - P) if kind == 'sum' else (n0 + cp + P)
    y0 = int(mp.min()); N = int(mp.max()) - y0 + 1
    Bs = []
    for a in range(nl):
        B = np.zeros(N); s = lp == a; np.add.at(B, mp[s] - y0, w[s]); Bs.append(B)
    logy = np.log(np.arange(N) + y0)
    nfft = sfft.next_fast_len(-(-2 * N // 8192) * 8192, real=True); KF = kernel_fft(st, nfft)   # >= 2N: no wrap-around
    SB = [sfft.irfft(sfft.rfft(B, nfft) * KF, nfft)[:N] for B in Bs]     # (S * B_b)[x] = sum_y S(|x - y|) B_b[y]
    diag_a = np.array([float((w[lp == a]**2 * np.log(mp[lp == a])).sum()) for a in range(nl)])
    ys = (P - cp) if kind == 'sum' else (-P - cp)
    Ea = np.array([float((w[lp == a] * st.lam[mp[lp == a]]).sum()) - na[a] * st.Sg[n0 + step * a] for a in range(nl)])
    M = np.zeros((nl, nl))
    for a in range(nl):
        for b in range(a, nl):
            coll = float((Bs[a] * Bs[b] * logy).sum())
            if a == b: coll -= diag_a[a]
            off = float((Bs[a] * SB[b]).sum()) + coll          # S(0) = 0, so equal varying slots enter only via coll
            sa, sb = lp == a, lp == b
            cab = na[b] * float((w[sa] * st.X[np.abs(ys[sa] + step * b)]).sum())
            cba = na[a] * float((w[sb] * st.X[np.abs(ys[sb] + step * a)]).sum())
            const = na[a] * na[b] * gamma_cached(st, int(step * (a - b)))
            v = off - cab - cba + const + (diag_a[a] if a == b else 0.0)
            M[a, b] = M[b, a] = v
    Wm = float(np.trace(M)); Btm = float(M.sum() - Wm)
    Wd = float((Ea**2).sum()); Btd = float(Ea.sum()**2 - Wd)
    return (Wd, Btd, Wm, Btm, float(diag_a.sum()))
