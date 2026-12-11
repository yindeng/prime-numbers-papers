"""primelab consres (moved from exp255 mirror255.c; -f option new, exp256): against brute force on small ranges."""
import os, subprocess
from collections import defaultdict
from sympy import primerange
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'consres')
QS = [3, 4, 5, 7, 8, 9, 10, 11, 12, 15, 24, 30]


def run(args):
    out = subprocess.run([BIN, *map(str, args)], capture_output=True, text=True, check=True).stdout
    T = defaultdict(dict)
    for line in out.splitlines():
        if line.startswith('#'): continue
        x, q, a, b, n, s1, s2 = line.split()
        T[(int(float(x)), int(q))][(int(a), int(b))] = (int(float(n)), int(float(s1)), int(float(s2)))
    return T


def brute(x0, xs):
    ps = list(primerange(2, xs[-1] + 2000))
    T = defaultdict(dict)
    for x in xs:
        for q in QS:
            d = defaultdict(lambda: [0, 0, 0])
            for p, p2 in zip(ps, ps[1:]):
                if p < max(x0, 17) or p >= x: continue
                g = p2 - p; c = d[(p % q, p2 % q)]
                c[0] += 1; c[1] += g; c[2] += g * g
            T[(x, q)] = {k: tuple(v) for k, v in d.items()}
    return T


def test_from_17():
    xs = [20000, 300000]
    assert run([3, *xs]) == brute(17, xs)


def test_from_x0():
    xs = [400000, 1000000]
    assert run(['-f', 250001, 4, *xs]) == brute(250001, xs)
