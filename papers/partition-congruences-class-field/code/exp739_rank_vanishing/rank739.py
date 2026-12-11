"""Exp 739: l-rank of the class group of Q(sqrt(-N)) (N = 3 mod 4 squarefree, discriminant -N) via lib binforms:
the l-Sylow subgroup is the closure of the l-parts f^m (m = h / l^v) of reduced prime forms of norm < 2000 (2 only
when it splits); r = log_l of |S| / |S^l|. Asserts that S was generated. Then tabulates vanishing (x = 0) by class
(chi_{-N}(2)) and rank. usage: python3 rank739.py L OUT_FILE H_FILE > table   (OUT_FILE in tw738.py format)
Writes per-twist ranks to OUT_FILE.rank<L> ("N rank")."""
import sys
from collections import Counter
import primelab
from primelab.binforms import compose, power, prime_form, _primes
PR = _primes(2000)

def lrank(N, h, l):
    if h % l: return 0
    I = (1, 1, (1 + N) // 4); v = 0; m = h
    while m % l == 0: m //= l; v += 1
    Sg = {I}
    for p in PR:
        if p == 2 and N % 8 != 7: continue
        f = prime_form(p, N)
        if f is None: continue
        g = power(f, m, N); new = set()
        for x in list(Sg):
            y = compose(x, g, N)
            while y not in Sg and y not in new: new.add(y); y = compose(y, g, N)
        Sg |= new
        if len(Sg) == l ** v: break
    assert len(Sg) == l ** v, (N, h)
    Sl = {power(x, l, N) for x in Sg}; q = len(Sg) // len(Sl); r = 0
    while q > 1: q //= l; r += 1
    return r

def main():
    l, fo, fh = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    print('#', primelab.provenance_line()); print('#', fo, 'l', l)
    h = dict(tuple(map(int, s.split())) for s in open(fh))
    C = Counter()
    with open(f'{fo}.rank{l}', 'w') as o:
        for s in open(fo):
            if s[0] == '#': continue
            t = s.split(); N, c2, x = int(t[0]), int(t[2]), int(t[3])
            r = lrank(N, h[N], l); o.write(f'{N} {r}\n'); C[(c2, r, x == 0)] += 1
    print('# chi2 rank twists vanishing share')
    for c2 in (1, -1):
        for r in range(5):
            n = C[(c2, r, True)] + C[(c2, r, False)]
            if n: print(c2, r, n, C[(c2, r, True)], f'{C[(c2, r, True)] / n:.4f}')

if __name__ == '__main__':
    main()
