"""Exp 266 scan: for each y, greedy sieve (best B, offset) + local search;
print rho(y) found and rho - pi(y). Usage: python3 scan266.py iters y1 y2 ..."""
import sys, time
sys.path.insert(0, '.')
from tuples266 import *

iters = int(sys.argv[1])
for y in map(int, sys.argv[2:]):
    t = time.time()
    best = (0,)
    for B in [int(p) for p in PR if p < 130]:
        for s in range(-y // 2 - 30, -y // 2 + 31, 2):
            k = len(greedy(s, y, B))
            if k > best[0]:
                best = (k, B, s)
    k0, B, s = best
    A = greedy(s, y, B)
    A = local_search(A, s, y, iters, np.random.default_rng(y), temp=0.5)
    assert is_admissible(A) and A.min() >= s and A.max() < s + y
    print(f"y={y} pi={pi(y)} greedy={k0} (B={B}, s={s}) local={len(A)} "
          f"excess={len(A) - pi(y)} t={time.time() - t:.0f}s", flush=True)
