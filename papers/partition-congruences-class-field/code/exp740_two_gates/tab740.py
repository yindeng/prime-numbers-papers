"""Exp 740: tabulate vanishing of 11a twists (tw736.py output) by Tamagawa lattice step T = 2^K and the 5-rank r of
Cl(Q(sqrt(-N))) (lib classrank). Writes OUT.rank5 ("N r"). usage: python3 tab740.py OUT_FILE H_FILE > table"""
import sys
from collections import Counter
import primelab
from primelab.classrank import lrank

def main():
    fo, fh = sys.argv[1], sys.argv[2]
    print('#', primelab.provenance_line()); print('#', fo)
    h = dict(tuple(map(int, s.split())) for s in open(fh))
    C = Counter()
    with open(fo + '.rank5', 'w') as o:
        for s in open(fo):
            if s[0] == '#': continue
            N, w, K, x, d = s.split(); N = int(N)
            r = lrank(N, h[N], 5); o.write(f'{N} {r}\n'); C[(2 ** int(K), r, int(x) == 0)] += 1
    print('# T r twists vanishing share')
    for T in (1, 4, 16, 64):
        for r in range(4):
            n = C[(T, r, True)] + C[(T, r, False)]
            if n: print(T, r, n, C[(T, r, True)], f'{C[(T, r, True)] / n:.4f}')

if __name__ == '__main__':
    main()
