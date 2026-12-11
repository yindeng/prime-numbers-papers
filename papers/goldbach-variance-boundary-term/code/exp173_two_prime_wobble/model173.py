"""Exp 173 model: the two-prime wobble from exp 171's consistent formula (no prime counts of the target sums here).

Half-sum H(N) = sum_{n<=L} Lambda(n) Lambda(N + s n), fixed slot n (actual Lambda), varying slot v = N + s n (HL across N),
E_H = H - S(N) K, S = linear2.singular(1,1,N) = 2 S_odd(N) for even N. With a_n = Lambda(n) for odd n (w_n = 2), the model gives
  <E_H^2> = sum_n a_n^2 2 log v_n + 8 C2 sum_{n1<n2} a1 a2 F(n2-n1) - 2 K * 4 S2 sum_n a_n r(n) + 4 K^2 S2,
  S2 = <S_odd^2> = prod_{l odd} (1 + 1/(l-1)^3),  X(n) = S2 r(n),  r(n) = prod_{l | n, l odd} [l(l-2)/(l-1)^2]/(1 + 1/(l-1)^3).
Pairs (exp 140, s=-1 there): R_-(N) = H with s = +1 (v = N + n), L = K = N.   Goldbach: R_+(N) = 2 H with s = -1 (v = N - n),
L = N/2 - 1, K = N/2, so <E_+^2> = 4 <E_H^2>.   V = sum_N <E^2> / sum_N S(N) D(N), D = linear2.D(1,1,sign,N).
Also the split parts at the first window: Goldbach geometry and pair geometry on n in [1, N/4) and [N/4, N/2), K = N/4.
Writes model173.json."""
import os, sys, math, json, gc
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab import linear2
from primelab.sieve import primes_upto

HERE = os.path.dirname(os.path.abspath(__file__))
C2 = linear2.C2
WINDOWS = {'3e6': (3 * 10**6, 12000), '3e7': (3 * 10**7, 6000), '1e8': (10**8, 3000)}   # even N in [H, H + W)
SPLIT_WINDOW = '3e6'

def tables(Lmax):
    linear2.build(Lmax + 2)
    a = np.zeros(Lmax + 1); k = np.searchsorted(linear2.NV, Lmax, 'right')
    a[linear2.NV[:k]] = linear2.NW[:k]; a[0::2] = 0.0
    odd = primes_upto(Lmax)[1:]
    F = np.ones(Lmax + 1); r = np.ones(Lmax + 1)
    for l in odd:
        l = int(l); F[l::l] *= (l - 1) / (l - 2); r[l::l] *= (l * (l - 2) / (l - 1)**2) / (1 + 1 / (l - 1.0)**3)
    S2 = math.exp(sum(math.log1p(1 / (int(l) - 1.0)**3) for l in odd))
    S2 *= math.exp(1 / (2 * Lmax**2))          # tail sum_{l > Lmax} (l-1)^-3 < 1/(2 Lmax^2): bound, negligible
    return a, F, r, S2

def offdiag_cum(a, F, L0, Lm):
    """{L: 8 C2 sum_{n1<n2<=L} a1 a2 F(n2-n1)} for L in [L0, Lm]: FFT autocorrelation at L0, then exact row updates."""
    n = 1 << int(2 * L0 + 2).bit_length()
    fx = np.fft.rfft(a[:L0 + 1], n); A = np.fft.irfft(fx * np.conj(fx), n)[:L0 + 1]; del fx
    off0 = 8 * C2 * float((F[1:L0 + 1] * A[1:]).sum()); del A; gc.collect()
    nf = 1 << int(2 * Lm + 2).bit_length()
    F0 = F[:Lm + 1].copy(); F0[0] = 0.0
    conv = np.fft.irfft(np.fft.rfft(a[:Lm + 1], nf) * np.fft.rfft(F0, nf), nf)[:Lm + 1]; del F0; gc.collect()
    cum = np.empty(Lm - L0 + 1); tot = off0
    for i, L in enumerate(range(L0, Lm + 1)):
        if L > L0 and a[L] > 0: tot += 8 * C2 * a[L] * conv[L]
        cum[i] = tot
    return cum

def predict_family(Ns, fam, a, F, r, S2):
    """fam 'pairs' or 'goldbach': (sum of predicted <E^2>, per-N predicted list)."""
    if fam == 'pairs': Ls = Ns.copy(); Ks = Ns.astype(float); sgn = 1
    else: Ls = Ns // 2 - 1; Ks = Ns / 2.0; sgn = -1
    L0, Lm = int(Ls.min()), int(Ls.max())
    cum = offdiag_cum(a, F, L0, Lm)
    pref = np.cumsum(a * 4 * r)
    nz = np.nonzero(a[:Lm + 1])[0]
    samp = np.unique(np.linspace(0, len(Ns) - 1, 31).astype(int))
    dg = []
    for i in samp:
        N, L = int(Ns[i]), int(Ls[i]); nn = nz[nz <= L]
        dg.append(float((a[nn]**2 * 2 * np.log(N + sgn * nn)).sum()))
    diag = np.interp(np.arange(len(Ns)), samp, dg)
    E2 = diag + cum[Ls - L0] - 2 * Ks * S2 * pref[Ls] + 4 * Ks * Ks * S2
    if fam == 'goldbach': E2 = 4 * E2
    return E2

def predict_split(Ns, a, F, r, S2):
    """Mean predicted <E^2> for the four split parts, exact formula (FFT per sampled N)."""
    pref = np.cumsum(a * 4 * r); nz = np.nonzero(a)[0]
    out = {k: [] for k in ('g_low', 'g_high', 'p_low', 'p_high')}
    for N in Ns[::200]:
        N = int(N)
        for key, (lo, hi, sgn) in {'g_low': (1, N // 4 - 1, -1), 'g_high': (N // 4, N // 2 - 1, -1),
                                   'p_low': (1, N // 4 - 1, 1), 'p_high': (N // 4, N // 2 - 1, 1)}.items():
            K = N / 4.0; nn = nz[(nz >= lo) & (nz <= hi)]
            x = a[lo:hi + 1]; n = 1 << int(2 * (hi - lo) + 2).bit_length()
            fx = np.fft.rfft(x, n); A = np.fft.irfft(fx * np.conj(fx), n)[:hi - lo + 1]
            off = 8 * C2 * float((F[1:hi - lo + 1] * A[1:]).sum())
            diag = float((a[nn]**2 * 2 * np.log(N + sgn * nn)).sum())
            out[key].append(diag + off - 2 * K * S2 * (pref[hi] - pref[lo - 1]) + 4 * K * K * S2)
    return {k: float(np.mean(v)) for k, v in out.items()}

if __name__ == '__main__':
    print(provenance_line(), flush=True)
    res = {}
    for wkey, (H, W) in WINDOWS.items():
        Ns = np.arange(H, H + W, 2, dtype=np.int64)
        a, F, r, S2 = tables(int(Ns.max()))
        SD = {}
        for fam, sign in (('pairs', -1), ('goldbach', 1)):
            S = np.array([linear2.singular(1, 1, int(N)) for N in Ns])
            D = np.array([linear2.D(1, 1, sign, int(N)) for N in Ns])
            E2 = predict_family(Ns, fam, a, F, r, S2)
            res[f'{fam}_{wkey}'] = {'H': H, 'W': W, 'V_pred': float(E2.sum() / (S * D).sum()),
                                    'E2_pred_mean': float(E2.mean()), 'SD_mean': float((S * D).mean())}
            print(f'{fam} {wkey}: V_pred = {res[f"{fam}_{wkey}"]["V_pred"]:.4f}  (S2 = {S2:.12f})', flush=True)
        if wkey == SPLIT_WINDOW:
            res['split_' + wkey] = predict_split(Ns, a, F, r, S2)
            print('split', wkey, res['split_' + wkey], flush=True)
        del a, F, r; gc.collect()
        json.dump(res, open(os.path.join(HERE, 'model173.json'), 'w'), indent=1)
