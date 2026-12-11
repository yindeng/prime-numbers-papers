"""Exp 207 grading. Usage: python3 grade207.py OUTTAG file1.npz [file2.npz ...]  (files with the same mode; summed).
Regions over (band a of p/N in 0.05 steps, d-bin c of DEDGES): TOTAL, UP (p >= 0.3N), LOW (p < 0.3N), CELL
(p in [.3N,.4N), d in (1e5, 3e5]), TOP (p >= 0.4N), SHORT (d <= 1e3).
  D173 = 2 (M173 - Q) / diag   shortfall against exp 173-type bookkeeping (actual near pair, HL far pair averaged over N)
  D4   = 2 (M4N - Q) / diag    shortfall against the k-resolved HL 4-point prediction given the near pair
  B    = D173 - D4             the bookkeeping term (deterministic given the near primes)
  (a) RAW / S4R, (b) RAW / S2N, (c) NEAR / S2CNT; 1 - (a) etc. against the deficit as a fraction of the raw count.
Errors: jackknife over the contiguous N blocks (all gaps in every block). -> grade207_OUTTAG_out.txt"""
import sys
import numpy as np
from common207 import I, HERE

def regions(nb, nd):
    a = np.arange(nb)[:, None] * np.ones(nd)[None, :]; c = np.ones(nb)[:, None] * np.arange(nd)[None, :]
    return {'TOTAL': np.ones((nb, nd), bool), 'UP': a >= 6, 'LOW': a < 6, 'CELL': (a >= 6) & (a < 8) & (c == 10),
            'TOP': a >= 8, 'SHORT': c <= 5, 'UP_d>1e4': (a >= 6) & (c >= 8), 'UP_d<=1e4': (a >= 6) & (c < 8)}

def jk(num, den):
    """ratio sum(num)/sum(den) and its delete-one-group jackknife se (num, den: arrays over groups)."""
    G = len(num); th = num.sum() / den.sum()
    t = np.array([(num.sum() - num[j]) / (den.sum() - den[j]) for j in range(G)])
    return th, float(np.sqrt((G - 1) / G * ((t - t.mean()) ** 2).sum()))

if __name__ == '__main__':
    tag = sys.argv[1]; files = sys.argv[2:]
    Z = [np.load(f) for f in files]
    acc = np.concatenate([z['acc'] for z in Z]); accs = np.concatenate([z['accs'] for z in Z], axis=0)
    dgb = np.concatenate([z['diagb'] for z in Z]); dg = float(dgb.sum())
    out = open(f'{HERE}/grade207_{tag}_out.txt', 'w')
    def say(s=''):
        print(s); out.write(s + '\n')
    for z, f in zip(Z, files):
        say(f'{f.split("/")[-1]}: {str(z["provenance"])}; N in [{int(z["N1"])}, {int(z["N2"])}), z = {int(z["z"])}, '
            f'mode {int(z["mode"])}, gfrac {float(z["gfrac"])}, ffrac {float(z["ffrac"])}, seed {int(z["seed"])}, '
            f'chunks {int(z["done"])}/{int(z["nchunks"])}')
    gf = float(Z[0]['gfrac'])
    say(f'diag {dg:.6e}; kept-gap fraction {gf}; D values are scaled by 1/gfrac (gaps sampled at random)')
    nb, nd = acc.shape[1], acc.shape[2]
    R = regions(nb, nd)
    G = acc.shape[0]; say(f'{G} N blocks')
    say('\n| region | D173 | D4 | B = D173 - D4 | (a) RAW/S4 | (b) RAW/S2N | (c) near/HL | S4N/S2N | deficit/RAW (D173) |')
    say('|---|---|---|---|---|---|---|---|---|')
    for name, m in R.items():
        Q = acc[:, m, I['Q']].sum(1); M1 = acc[:, m, I['M173']].sum(1); M4 = acc[:, m, I['M4N']].sum(1)
        den = dgb * gf / 2.0
        d173 = jk(M1 - Q, den); d4 = jk(M4 - Q, den); b = jk(M1 - M4, den)
        raw = accs[:, m, I['RAW']].sum(1)
        a_ = jk(raw, accs[:, m, I['S4R']].sum(1)); b_ = jk(acc[:, m, I['RAW']].sum(1), acc[:, m, I['S2N']].sum(1))
        c_ = jk(accs[:, m, I['NEAR']].sum(1), accs[:, m, I['S2CNT']].sum(1))
        s4n = jk(acc[:, m, I['S4N']].sum(1), acc[:, m, I['S2N']].sum(1))
        frac = (M1 - Q).sum() / acc[:, m, I['RAW']].sum()
        say(f'| {name} | {d173[0]:+.4f} ± {d173[1]:.4f} | {d4[0]:+.4f} ± {d4[1]:.4f} | {b[0]:+.4f} ± {b[1]:.4f} | '
            f'{a_[0]:.5f} ± {a_[1]:.5f} | {b_[0]:.5f} ± {b_[1]:.5f} | {c_[0]:.5f} ± {c_[1]:.5f} | '
            f'{s4n[0]:.7f} ± {s4n[1]:.7f} | {frac:.2e} |')
    # fully random bookkeeping (near pair random too), on the fully random-pass gaps, scaled by the near weight
    say('\nFully random bookkeeping (all four slots HL; on the fully random-pass gaps, scaled to all gaps by NEAR):')
    for name, m in R.items():
        sc = acc[:, m, I['NEAR']].sum() / max(accs[:, m, I['NEAR']].sum(), 1e-300)
        br = 2 * (accs[:, m, I['M173R']].sum() - accs[:, m, I['M4R']].sum()) * sc / (dg * gf)
        bn = 2 * (accs[:, m, I['M173']].sum() - accs[:, m, I['M4N']].sum()) * sc / (dg * gf)
        say(f'  {name:10s} B_random {br:+.4f}   B (near actual, same gaps) {bn:+.4f}')
    # map of D173 and D4 by coarse band (0.1) x coarse d
    coarse = [(0, 6, 'd<=1e3'), (6, 8, '1e3-1e4'), (8, 10, '1e4-1e5'), (10, 11, '1e5-3e5'), (11, 12, '3e5-1e6')]
    for st, lab in (('D173', 'M173'), ('D4', 'M4N'), ('B', None)):
        say(f'\nmap of {st} (rows p/N in 0.1, columns d):')
        say('| p/N | ' + ' | '.join(c[2] for c in coarse) + ' |'); say('|---' * (len(coarse) + 1) + '|')
        for r in range(5):
            cells = []
            for c0, c1, _ in coarse:
                sl = (slice(None), slice(2 * r, 2 * r + 2), slice(c0, c1))
                if lab is None: num = (acc[sl + (I['M173'],)] - acc[sl + (I['M4N'],)]).sum((1, 2))
                else: num = (acc[sl + (I[lab],)] - acc[sl + (I['Q'],)]).sum((1, 2))
                v = jk(num, dgb * gf / 2.0)
                cells.append(f'{v[0]:+.4f} ± {v[1]:.4f}')
            say(f'| [{r / 10:.1f},{(r + 1) / 10:.1f}) | ' + ' | '.join(cells) + ' |')
    out.close()
