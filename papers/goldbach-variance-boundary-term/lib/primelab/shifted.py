"""Exp 187: Goldbach deformed to p^a + q^a in [n, n+1) (sum) or q^a - p^a in [n, n+1) (difference), a = 1 + delta.
(primelab.shifted: moved unchanged from exp 187 pow187.py for exp 188; only this line is new.)

For a fixed slot p (half-sum: p^a < n/2 for sums, p^a <= n/2 for differences), the varying slot is the integer m_p(n) in
J_p(n) = [(n -/+ p^a)^(1/a), (n + 1 -/+ p^a)^(1/a)) if there is one (J is shorter than 1 for a > 1). Each term is a pair whose
sum (difference) is the integer t_p = p + m_p (m_p - p); write c_p = t_p - n.
Counts: H(n) = sum_{prime powers p <= L, p odd, present} Lambda(p) Lambda(m_p(n)).
Main term: M(n) = sum_{integers p <= L, present} S(t_p(n)), S = Goldbach singular series (2 C2 F(t) for even t, 0 for odd t).
E(n) = H(n) - M(n). Model (HL, fixed slot actual, average over n; exp 173 with shifted targets), at the window centre:
  <E^2> = sum_p a_p^2 log m_p + sum_{p1 != p2} a a S(m1 - m2) - 2 sum_p a_p sum_c h(c) X(c - c_p + p_sign) + sum_k Gamma(k) (h*h)(k)
  h(c) = #{integers p <= L present with c_p = c};  X(o) = <S(n+o) Lambda(n)> = 2 [o odd] S2 r(o);
  Gamma(k) = <S(n) S(n+k)> = 2 [k even] prod_l (1 + 1/(l-1)^3 if l | k else B_l), B_l = A(l^2-2l+2)/(l-1)^2, A = l(l-2)/(l-1)^2.
  For a sum, o = c' - c_p + p; for a difference, o = c' - c_p - p.
Evaluated exactly at single n (window W = 1): near p = n/2 the sum offsets c_p are stationary, so the structure must not be
carried across n. At delta = 0 every c_p = 0 and this is exp 173's formula averaged over all n (odd n contribute ~0), i.e. half its even-n value."""
import math
import numpy as np

def tables(T):
    """F(t) over odd primes, r(o), S2, C2, B-product for t < T."""
    from primelab.sieve import primes_upto
    odd = primes_upto(T)[1:]
    F = np.ones(T); r = np.ones(T)
    for l in odd:
        l = int(l); F[l::l] *= (l - 1) / (l - 2); r[l::l] *= (l * (l - 2) / (l - 1)**2) / (1 + 1 / (l - 1.0)**3)
    S2 = math.exp(sum(math.log1p(1 / (int(l) - 1.0)**3) for l in odd))
    C2 = math.exp(sum(math.log1p(-1 / (int(l) - 1.0)**2) for l in odd))
    return F, r, S2, C2, odd

def Bl(l):
    A = l * (l - 2) / (l - 1)**2
    return A * (l * l - 2 * l + 2) / (l - 1)**2

class Gamma:
    def __init__(self, odd):
        self.odd = [int(l) for l in odd]
        self.G0 = math.exp(sum(math.log(Bl(l)) for l in self.odd))
    def __call__(self, k):
        if k % 2: return 0.0
        g = 2 * self.G0; k = abs(k)
        if k == 0: return 2 * math.exp(sum(math.log1p(1 / (l - 1.0)**3) for l in self.odd))
        while k % 2 == 0: k //= 2
        for l in self.odd:
            if l * l > k: break
            if k % l == 0:
                g *= (1 + 1 / (l - 1.0)**3) / Bl(l)
                while k % l == 0: k //= l
        if k > 1:
            l = k; g *= (1 + 1 / (l - 1.0)**3) / Bl(l)
        return g

def slot(P, n, a, kind):
    """(present mask, m) for fixed slots P (int array) at n."""
    if a == 1.0:
        m = n - P if kind == 'sum' else n + P
        return np.ones(len(P), bool), m.astype(np.int64)
    Pa = np.power(P.astype(float), a)
    if kind == 'sum':
        lo = np.power(np.maximum(n - Pa, 0.0), 1 / a); hi = np.power(np.maximum(n + 1 - Pa, 0.0), 1 / a)
    else:
        lo = np.power(n + Pa, 1 / a); hi = np.power(n + 1 + Pa, 1 / a)
    m = np.ceil(lo).astype(np.int64)
    return m < hi, m

def Lmax(n, a, kind):
    """largest fixed slot: p^a < n/2 (sum) or p^a <= n/2 (difference)."""
    L = int(math.floor((n / 2.0)**(1 / a)))
    while L > 0 and (L ** a >= n / 2.0 if kind == 'sum' else L ** a > n / 2.0): L -= 1
    return L

class Setup:
    """Lambda to Ntop*1.6, odd prime powers with weights, F/r tables, Gamma."""
    def __init__(self, Ntop):
        from primelab import linear2
        M = int(1.6 * Ntop) + 10
        linear2.build(M)
        self.lam = np.zeros(M + 1); self.lam[linear2.NV] = linear2.NW
        k = linear2.NV % 2 == 1
        self.PV, self.PW = linear2.NV[k], linear2.NW[k]
        self.F, self.r, self.S2, self.C2, odd = tables(int(1.6 * Ntop) + 10)
        self.G = Gamma(odd)
        T = len(self.F)
        self.Sg = 2 * self.C2 * self.F; self.Sg[1::2] = 0.0; self.Sg[0] = 0.0      # S(t) and the pair factor S(g), g >= 1
        self.X = 2 * self.S2 * self.r; self.X[0::2] = 0.0                          # X(o), o >= 1

def fftcorr_auto(B):
    n = 1 << int(2 * len(B)).bit_length()
    f = np.fft.rfft(B, n); return np.fft.irfft(f * np.conj(f), n)[:len(B)]

def window(st, a, kind, n0, W):
    """measured and model mean <E^2> (and model diagonal) over n in [n0 - W//2, n0 + W - W//2)."""
    L = Lmax(n0, a, kind)
    Pall = np.arange(1, L + 1, dtype=np.int64)
    pres, m = slot(Pall, n0, a, kind)
    t = (Pall + m) if kind == 'sum' else (m - Pall)
    c = (t - n0)[pres]
    cmin, cmax = int(c.min()), int(c.max())
    h = np.bincount(c - cmin, minlength=cmax - cmin + 1).astype(float)
    k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]
    prs, mp = slot(P, n0, a, kind)
    P, w, mp = P[prs], w[prs], mp[prs]
    tp = (P + mp) if kind == 'sum' else (mp - P); cp = tp - n0
    # model
    diag = float((w * w * np.log(mp)).sum())
    y0 = int(mp.min()); B = np.zeros(int(mp.max()) - y0 + 1); B[mp - y0] = w
    A = fftcorr_auto(B); g = np.arange(1, len(A))
    off = 2 * float((A[1:] * st.Sg[g]).sum())
    ys = (P - cp) if kind == 'sum' else (-P - cp)                          # o = c' + ys
    olo, ohi = int(ys.min()) + cmin, int(ys.max()) + cmax
    oo = np.arange(olo, ohi + 1); Xo = st.X[np.abs(oo)]
    # G(y) = sum_c h(c) X(c + y): correlation of Xo with h
    from scipy.signal import fftconvolve
    Gfull = fftconvolve(Xo, h[::-1], mode='valid')                          # index j <-> y = olo - cmin + j
    cross = float((w * Gfull[ys - (olo - cmin)]).sum())
    hh = np.correlate(h, h, mode='full'); ks = np.arange(-(len(h) - 1), len(h))
    const = float(sum(hh[i] * st.G(int(kk)) for i, kk in enumerate(ks) if hh[i] != 0))
    model = diag + off - 2 * cross + const
    # data
    Ns = np.arange(n0 - W // 2, n0 + W - W // 2)
    cs = np.arange(cmin, cmax + 1)
    E2 = []
    for n in Ns:
        pr, mm = slot(P, int(n), a, kind)
        H = float((w[pr] * st.lam[mm[pr]]).sum())
        Mn = float((h * st.Sg[n + cs]).sum())
        E2.append((H - Mn)**2)
    return dict(meas=float(np.mean(E2)), model=model, diag=diag, L=L, cspread=float(np.std(cp)), crange=cmax - cmin,
                parts=(diag, off, cross, const))
