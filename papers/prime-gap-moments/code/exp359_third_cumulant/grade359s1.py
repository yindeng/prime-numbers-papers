"""Exp 359 (post hoc, stride 1): grade359.py applied to counts359s1_*.txt (every window start). Usage: python3 grade359s1.py"""
import os, sys
from fractions import Fraction as Fr
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

XS = [10**9, 10**10, 10**11, 10**12]

def stats(S):
    n, s1, s2, s3 = (Fr(int(v)) for v in S[:4])
    m = s1 / n; k2 = s2 / n - m * m; k3 = s3 / n - 3 * m * s2 / n + 2 * m**3
    c3 = k3 - 3 * k2 + 2 * m
    return np.array([float(m), float(k2 / m), float(c3 / m), float(k3 / m)])

def main():
    pred = {}
    for l in open('pred359_table.txt'):
        if l.startswith('#'): continue
        a, b, c, d = [p.split() for p in l.split('|')]
        pred[(int(float(a[0])), int(a[2]))] = dict(k1=float(c[0]), vm=float(c[1]), c3=float(c[2]), k3=float(c[3]),
                                                   c3n=float(d[0]), k3n=float(d[1]))
    out = [provenance_line(), '# X H | k1 meas/pred | Var/mean meas pred diff | c3/c1 meas +- sd, HL, ratio, z_HL, z_null, z_Poisson | k3/k1 meas HL']
    rows = []
    for X in XS:
        blocks = {}
        for l in open(f'counts359s1_{X}.txt'):
            v = list(map(int, l.split())); blocks.setdefault(v[0], []).append(np.array(v[2:], dtype=object))
        for H, bl in sorted(blocks.items()):
            bl = np.array(bl, dtype=object); tot = bl.sum(0); NB = len(bl)
            full = stats(tot)
            jk = np.array([stats(tot - bl[i]) for i in range(NB)])
            sd = np.sqrt((NB - 1) / NB * ((jk - jk.mean(0))**2).sum(0))
            p = pred[(X, H)]
            z = lambda val, ref, i: (val - ref) / sd[i]
            rows.append((X, H, full, sd, p))
            out.append(f"{X:.0e} {H:5d} | {full[0]/p['k1']:.5f} | {full[1]:.4f} {p['vm']:.4f} {full[1]-p['vm']:+.4f} | "
                       f"{full[2]:.4f} +- {sd[2]:.4f}, {p['c3']:.4f}, {full[2]/p['c3']:.3f}, {z(full[2],p['c3'],2):+.1f}, "
                       f"{z(full[2],p['c3n'],2):+.1f}, {z(full[2],0,2):+.1f} | {full[3]:.4f} {p['k3']:.4f}")
    # criteria
    P1 = all(abs(f[2] - p['c3']) < min(abs(f[2] - p['c3n']), abs(f[2])) and abs(f[2] - p['c3n']) / s[2] > 5 and abs(f[2]) / s[2] > 5
             for X, H, f, s, p in rows)
    big = [(X, H, f[2] / p['c3']) for X, H, f, s, p in rows if p['c3'] / s[2] > 20]
    P2 = all(0.95 <= r <= 1.05 for _, _, r in big)
    P3 = all(abs(f[1] - p['vm']) <= 0.02 for X, H, f, s, p in rows)
    out.append(f"# P1 (closer to HL than null/Poisson; both rejected >5 sigma, every cell): {'PASS' if P1 else 'FAIL'}")
    out.append(f"# P2 (c3 meas/HL in [0.95,1.05] where HL > 20 sigma; {len(big)} cells): {'PASS' if P2 else 'FAIL'}"
               f"  ratios {min(r for *_, r in big):.3f}-{max(r for *_, r in big):.3f}")
    out.append(f"# P3 (|Var/mean - HL| <= 0.02, every cell): {'PASS' if P3 else 'FAIL'}")
    open('grade359s1_out.txt', 'w').write('\n'.join(out) + '\n'); print('\n'.join(out))

if __name__ == '__main__':
    main()
