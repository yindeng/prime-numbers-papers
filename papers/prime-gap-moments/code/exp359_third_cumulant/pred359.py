"""Exp 359: write the registered predictions (pred359_table.txt). Usage: python3 pred359.py"""
import numpy as np
import model359 as m
from primelab import provenance_line

RANGES = [(10**9, 10**8), (10**10, 10**9), (10**11, 10**10), (10**12, 2 * 10**10)]
HS = [30, 100, 300, 1000, 3000]

def main():
    k, T2, T3, raw = m.series_tables(3000)
    open('series359_out.txt', 'w').write(provenance_line() + '\n' + raw)
    lines = [provenance_line(),
             '# X R H | P R3 | model (pooled over x in [X,X+R)): k1 Var/mean c3/c1 k3/k1 | pair-only null c3/c1 k3/k1 | Poisson c3/c1=0 k3/k1=1']
    for X, R in RANGES:
        for H in HS:
            P, R3 = m.PR(H, k, T2, T3)
            a = m.mixture(H, X, R, P, R3); b = m.mixture(H, X, R, P, R3, null=True)
            lines.append(f"{X:.0e} {R:.0e} {H} | {float(P):.6f} {float(R3):.6f} | {float(a['k1']):.6f} "
                         f"{float(a['k2']/a['k1']):.6f} {float(a['c3']/a['c1']):.6f} {float(a['k3']/a['k1']):.6f} | "
                         f"{float(b['c3']/b['c1']):.6f} {float(b['k3']/b['k1']):.6f}")
    open('pred359_table.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))

if __name__ == '__main__':
    main()
