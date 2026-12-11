"""Exp 221, test T1 (mechanism): exp 220's per-(gap group, d bin) sums of Q - M4N (TOTAL over p/N bands and N blocks)
against the far-window prediction alone,
  P(g) = S2(g) sum_m w_g(m) [delta_m delta_{m+g} - c(g)],  w_g(m) = #even N in [max(N1, m+g+3), min(N2, 2m)),
(far pair m < m+g; the near pair N-m-g, N-m replaced by its HL mean S2(g) per N). w = A(m) - B(m+g) with A(m) = E(2m),
B(u) = E(u+3), E(v) = #even N in [N1, min(v, N2)); exact for g <= N1/2 - 3 (bins 0-7; bin 8 approximate).
Also the Gaussian-HL and independent-gap variances of each bin's gap-level D4 term (2 P / diag), with the effective
per-gap weight a_g = S2(g) sqrt(sum_m w_g(m)^2) (window treated as smooth), and union_hl for unions of bins.
Usage: python3 t1_221.py tag(of run220) -> printed; t1_221_{tag}.npz"""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table
from primelab.bsample import sample_gaps
from hl221 import pair_tables, spectrum, bin_var, iid_var, c0, smooth_periodogram
E220 = os.path.join(HERE, '../exp220_gap_groups')
_cache = {}
def setup(tag):
    if tag in _cache: return _cache[tag]
    r = np.load(os.path.join(E220, f'run220_{tag}.npz')); N1, N2, z = int(r['N1']), int(r['N2']), int(r['z'])
    M = N2 + 10; v = np.arange(M + 1)
    Ev = lambda u: np.clip((np.minimum(u, N2) - N1 + 1) // 2, 0, None).astype(float)
    A = Ev(2 * v); B = Ev(v + 3); odd = (v % 2 == 1).astype(float)
    K = N2 // 2; c, S2 = pair_tables(K // 2 + 1, z)
    gall = np.arange(2, K + 1, 2); Ao = A[1::2]
    # W2(g) = sum over odd m <= M - g of (A(m) - B(m+g))_+^2, on a subsample of g, interpolated
    gsub = gall[::max(1, len(gall) // 400)]
    w2s = np.array([((Ao[:len(Ao) - gg // 2] - B[1 + gg::2][:len(Ao) - gg // 2]).clip(0) ** 2).sum() for gg in gsub])
    W2 = np.interp(gall, gsub, w2s)
    Lg = 1 << int(math.ceil(math.log2(2 * K + 2)))
    S = spectrum(c, c0(0.75 * N1, z), N1 // 2, Lg)              # far window ~ (N1/2, 1.1 N1)
    lam = mangoldt_upto(M); mu = muz_table(M, z); d = lam - mu; d[0::2] = 0.0
    Se = smooth_periodogram(d[(N1 // 2) | 1:N2:2], Lg)            # empirical spectrum of the far window (odd m)
    a_all = np.zeros(Lg); a_all[gall // 2] = S2[gall // 2] * np.sqrt(W2)
    out = dict(r=r, N1=N1, N2=N2, z=z, M=M, A=A, B=B, odd=odd, K=K, c=c, S2=S2, S=S, Se=Se, d=d, a_all=a_all, Lg=Lg)
    _cache[tag] = out; return out
def bin_mask(s, bins):
    de = s['r']['dedges']; m = np.zeros(s['Lg'], bool); k = np.arange(s['Lg'])
    for b in bins: m |= (2 * k > de[b]) & (2 * k <= de[b + 1]) & (2 * k <= s['K'])
    return m
def union_hl(tag, bins, spec='S'):
    """Gaussian variance of the gap-level term (before the factor 2/diag) for a union of bins; spec 'S' (HL) or 'Se' (empirical)."""
    s = setup(tag); a = np.where(bin_mask(s, bins), s['a_all'], 0.0); return bin_var(s[spec], a, 1.0)
def main(tag):
    s = setup(tag); r = s['r']; N1, N2, z, M, K = s['N1'], s['N2'], s['z'], s['M'], s['K']
    acc = r['acc']; de = r['dedges']; G = int(r['G']); diag = r['diagb'].sum()
    meas = (acc[..., 1] - acc[..., 0]).sum((1, 2))                     # [group, bin] of Q - M4N
    d = s['d']
    A, B, odd, c, S2 = s['A'], s['B'], s['odd'], s['c'], s['S2']
    Lf = 1 << int(math.ceil(math.log2(2 * M + 2)))
    fd = np.fft.rfft(d, Lf); fA = np.fft.rfft(A * d, Lf); fB = np.fft.rfft(B * d, Lf)
    cA = np.fft.irfft(np.conj(fA) * fd, Lf)[:K + 1]                   # sum_m A(m) d_m d_{m+g}
    cB = np.fft.irfft(np.conj(fd) * fB, Lf)[:K + 1]                   # sum_m d_m B(m+g) d_{m+g}
    PAo = np.concatenate([[0.0], np.cumsum(A * odd)]); PBo = np.concatenate([[0.0], np.cumsum(B * odd)])
    gs, gr, _ = sample_gaps(N2, 1.0, int(r['seed']), G); grp = np.full(K + 1, -1); grp[gs] = gr
    nb = len(de) - 1; pred = np.zeros((G, nb)); hl = np.zeros(nb); iid = np.zeros(nb); ev = np.zeros(nb)
    for b in range(nb):
        g = np.arange(de[b] + 2 - de[b] % 2, min(de[b + 1], K) + 1, 2)
        k = g // 2; sumw = PAo[M - g + 1] - (PBo[M + 1] - PBo[g + 1])  # sum over odd m <= M - g of A(m) - B(m+g)
        P = S2[k] * (cA[g] - cB[g] - c[k] * sumw)
        np.add.at(pred[:, b], grp[g], P)
        a = np.where(bin_mask(s, [b]), s['a_all'], 0.0); hl[b] = bin_var(s['S'], a, 1.0); iid[b] = iid_var(s['S'], a, 1.0); ev[b] = bin_var(s['Se'], a, 1.0)
    prov = provenance_line(); out = [prov, f'run220_{tag}: N1 = {N1}, groups {G}; per bin: corr(measured, predicted) over groups, slope, '
                                     'sd ratio, Gaussian sd of the gap-level D4 term (HL spectrum, empirical spectrum, iid)']
    cors = []
    for b in range(nb):
        x, y = pred[:, b], meas[:, b]
        cr = np.corrcoef(x, y)[0, 1]; sl = (x - x.mean()) @ (y - y.mean()) / ((x - x.mean()) @ (x - x.mean())); cors.append(cr)
        out.append(f'  bin{b} ({de[b]},{de[b+1]}]: corr {cr:+.4f}  slope {sl:.3f}  sd(meas)/sd(pred) {y.std() / x.std():.3f}'
                   f'  HL sd {2 * math.sqrt(hl[b]) / diag:.5f}  emp sd {2 * math.sqrt(ev[b]) / diag:.5f}  iid sd {2 * math.sqrt(iid[b]) / diag:.5f}')
    QM173 = (acc[..., 1] - acc[..., 2]).sum((0, 1, 2)); tot = pred.sum(0)
    out.append('  bin totals as D173 = 2 (M173 - Q) / diag, measured | far-window prediction: ' + '  '.join(f'{-2 * a / diag:+.4f}|{-2 * b / diag:+.4f}' for a, b in zip(QM173, tot)))
    out.append(f'  P1 at this height (corr >= 0.98 in all bins): {"pass" if min(cors) >= 0.98 else "FAIL"} (min {min(cors):.4f})')
    np.savez(os.path.join(HERE, f't1_221_{tag}.npz'), provenance=prov, pred=pred, meas=meas, QM173=QM173, hl=hl, ev=ev, iid=iid, diag=diag, dedges=de, cors=np.array(cors))
    txt = '\n'.join(out); print(txt); return txt
if __name__ == '__main__': main(sys.argv[1])
