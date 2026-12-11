"""Exp 210: P1-P5 of pred210.txt from the registered runs. Usage: python3 grade210_p.py [LO HI] -> grade210_p_out.txt (registered: r1 r3; other tags write grade210_p_LO_HI_out.txt)
Quantities are functions of the per-group sums of the low-height sample (r1) and the high-height sample (r3), which are
independent. Every error is a two-sample jackknife: delete-one-group over r1's groups with r3 fixed, and over r3's groups
with r1 fixed, combined in quadrature. Correlations between z within a sample (shared gaps) are thus kept exactly."""
import os, sys, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.bsample import b_num, b_den, b_masks

ZS = (7, 11, 13, 19, 31)
LO, HI = 'r1', 'r3'
NLO, NHI = 1.5e6, 1.5e7          # midpoints of the bands

def cols(tag, key):
    """per-group (numerator, denominator) of B for each z, region key."""
    out = {}
    for z in ZS:
        r = np.load(os.path.join(HERE, f'run210_{tag}_z{z}.npz'))
        out[z] = (b_num(r['acc'], b_masks(r)[key]), b_den(r))
    return out

def B(sums, z):
    n, d = sums[z]; return n / d

def two_jk(f, lo, hi):
    """f(lo_sums, hi_sums) -> value; lo, hi: {z: (num array, den array)} over groups. Two-sample jackknife se."""
    S = lambda c, j=None: {z: (n.sum() - (n[j] if j is not None else 0), d.sum() - (d[j] if j is not None else 0)) for z, (n, d) in c.items()}
    th = f(S(lo), S(hi)); var = 0.0
    for which in (0, 1):
        c = lo if which == 0 else hi; G = len(next(iter(c.values()))[0])
        t = np.array([f(S(lo, j), S(hi)) if which == 0 else f(S(lo), S(hi, j)) for j in range(G)])
        var += (G - 1) / G * ((t - t.mean()) ** 2).sum()
    return th, math.sqrt(var)

R = lambda z: (lambda lo, hi: B(hi, z) / B(lo, z))
RD = lambda z: (lambda lo, hi: (B(hi, z) - B(hi, 31)) / (B(lo, z) - B(lo, 31)))

if __name__ == '__main__':
    if len(sys.argv) > 2: LO, HI = sys.argv[1:3]
    out = [provenance_line(), f'samples: {LO} (low), {HI} (high)']
    for key in ('TOTAL', 'UP', 'LOW'):
        lo, hi = cols(LO, key), cols(HI, key)
        Rs = {z: two_jk(R(z), lo, hi) for z in ZS}
        out.append(f'{key}: R(z) = B(1-2e7) / B(1-2e6): ' + '  '.join(f'z={z} {v:.4f} ± {s:.4f}' for z, (v, s) in Rs.items()))
        RDs = {z: two_jk(RD(z), lo, hi) for z in ZS[:-1]}
        out.append(f'{key}: z-dependent part ratio [B(z)-B(31)]_hi/[..]_lo: ' + '  '.join(f'z={z} {v:.4f} ± {s:.4f}' for z, (v, s) in RDs.items()))
        if key == 'TOTAL':
            (r7, s7), (r31, s31) = Rs[7], Rs[31]
            if r7 < 1 - 3 * s7 and r31 > 1 + 3 * s31: dec = 'crossing'
            elif abs(r7 - 1) <= 3 * s7 and abs(r31 - 1) <= 3 * s31: dec = 'flat'
            else: dec = 'other'
            P1 = f'P1 (decision): R_TOT(7) = {r7:.4f} ± {s7:.4f}, R_TOT(31) = {r31:.4f} ± {s31:.4f} -> {dec}'
            vals = [Rs[z][0] for z in ZS]
            P2 = f'P2 (R_TOT increases with z): {" < ".join(f"{v:.4f}" for v in vals)} -> {"pass" if all(a < b for a, b in zip(vals, vals[1:])) else "FAIL"}'
            dd = two_jk(lambda lo_, hi_: RD(19)(lo_, hi_) - RD(7)(lo_, hi_), lo, hi)
            shr = all(RDs[z][0] < 1 - 3 * RDs[z][1] for z in ZS[:-1])
            P3 = (f'P3 (z-dependent part shrinks at every z, not by one factor): ratios ' + ', '.join(f'{RDs[z][0]:.4f}' for z in ZS[:-1]) +
                  f' each < 1 - 3 se: {shr}; ratio(19) - ratio(7) = {dd[0]:+.4f} ± {dd[1]:.4f} > 3 se: {dd[0] > 3 * dd[1]} -> '
                  f'{"pass" if shr and dd[0] > 3 * dd[1] else "FAIL"}')
            g = (math.log(NLO) / math.log(NHI)) ** 2; v, s = RDs[7]
            P4 = f'P4 (1/log^2 N guess): ratio(z=7) = {v:.4f} ± {s:.4f} vs {g:.4f} ({(v - g) / s:+.2f} se) -> {"pass" if abs(v - g) <= 2 * s else "FAIL"}'
            g5 = math.log(NHI) / math.log(NLO)
            P5 = f'P5 (log N guess): R_TOT(31) = {r31:.4f} ± {s31:.4f} vs {g5:.4f} ({(r31 - g5) / s31:+.2f} se) -> {"pass" if abs(r31 - g5) <= 2 * s31 else "FAIL"}'
    out += ['', P1, P2, P3, P4, P5]
    txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'grade210_p_out.txt' if (LO, HI) == ('r1', 'r3') else f'grade210_p_{LO}_{HI}_out.txt'), 'w').write(txt + '\n')
