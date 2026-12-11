"""Exp 237: second-order constant of the large-prime-factor share for p+a, seven shifts, three heights.
usage: python3 ana237.py [data]   (reads model237_h*_a*.txt [and data237_h*_a*.txt])"""
import os, sys, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.lpflaw import hist, dens, K_shift, GAMMA

HS = [12, 15, 18]
AS = [-1, 1, 2, 4, 6, 30, 210]
CS = [0.5, 0.6, 0.7, 0.8]


def offsets(H, Lx):
    return [(dens(H, c) - math.log(1 / c)) * Lx for c in CS]


if __name__ == '__main__':
    data = len(sys.argv) > 1 and sys.argv[1] == 'data'
    print(provenance_line())
    print('# offset = (share with P+(p+a) > p^c  -  log(1/c)) * log x0, at c = 0.5, 0.6, 0.7, 0.8')
    print('# K_a = gamma + sum_{l|a} log l/(l-1) - sum_{l!|a} log l/(l-1)^2;  base (random m of the parity of p+a): '
          f'gamma + log 2 = {GAMMA + math.log(2):.4f} (m odd), gamma - log 2 = {GAMMA - math.log(2):.4f} (m even)')
    for h in HS:
        Lx = h * math.log(10)
        print(f'\n## p in (1e{h}, 1e{h}+2e9]')
        print('   a     K_a      model offsets                     base offsets' + ('                      data offsets                      N(data)   share(p+a prime) d/m' if data else ''))
        for a in AS:
            f = f'model237_h{h}_a{a}.txt'
            M, B = hist(f, 0), hist(f, 1)
            s = f'  {a:4d}  {K_shift(a):+.4f}  ' + ' '.join(f'{v:+.3f}' for v in offsets(M, Lx)) + '   ' + ' '.join(f'{v:+.3f}' for v in offsets(B, Lx))
            if data:
                D = hist(f'data237_h{h}_a{a}.txt', 2)
                s += '   ' + ' '.join(f'{v:+.3f}' for v in offsets(D, Lx)) + f'   {D.sum():.0f}  {D[1000]/D.sum():.5f}/{M[1000]/M.sum():.5f}'
            print(s)
