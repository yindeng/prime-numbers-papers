"""exp262: exact checks of the two symmetries of Hardy–Littlewood local densities used in the derivation.
(A) finite-level lemma: for m = lcm(q, 2*3*5*7*11*13) and every tuple H in [0, g] containing 0 and g,
    #{n mod m : n = a (q), gcd(n+h, m) = 1 for h in H}
    is unchanged by (H, a) -> (g - H, -a - g)   [mirror]   and by a -> a + c, c = 0 mod rad(q)   [translation],
    and does change under other shifts that keep a a unit (e.g. q = 5).
(B) consequence for the HL inclusion–exclusion prediction of consecutive pairs with fixed gap g (all orders in 1/log x)."""
import itertools, math, random
from math import gcd

def rad(q): return math.prod(p for p in range(2, q + 1) if q % p == 0 and all(p % r for r in range(2, p)))
def lcm(a, b): return a * b // gcd(a, b)

def local_count(q, a, H, m):
    return sum(1 for n in range(a % q, m, q) if all(gcd(n + h, m) == 1 for h in H))

random.seed(262)
print("(A) finite-level lemma, m = lcm(q, 30030)")
tot = {'mirror': [0, 0], 'translation': [0, 0], 'other shift': [0, 0]}
for q in [3, 4, 5, 7, 8, 9, 12]:
    m = lcm(q, 30030); U = [a for a in range(q) if gcd(a, q) == 1]
    for trial in range(40):
        g = random.choice(range(2, 31, 2)); inner = [j for j in range(2, g, 2) if random.random() < 0.3]
        H = [0] + inner + [g]; a = random.choice(U)
        base = local_count(q, a, H, m)
        mir = local_count(q, (-a - g) % q, [g - h for h in H], m)
        tot['mirror'][0] += 1; tot['mirror'][1] += (base == mir)
        for c in range(rad(q), q, rad(q)):
            tot['translation'][0] += 1; tot['translation'][1] += (base == local_count(q, (a + c) % q, H, m))
        for c in range(1, q):
            if c % rad(q) and gcd(a + c, q) == 1:
                tot['other shift'][0] += 1; tot['other shift'][1] += (base == local_count(q, (a + c) % q, H, m))
for k, (n, eq) in tot.items(): print(f"  {k:12s}: {eq}/{n} equal")

# (B) HL prediction for consecutive pairs with gap g, p = a (mod q): inclusion–exclusion over even interior points.
def primes_upto(n):
    s = bytearray([1]) * (n + 1); s[0:2] = b'\x00\x00'
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(n + 1) if s[i]]
PR = primes_upto(20000)
def series(q, a, H):
    """HL constant for #{n <= x : n = a (q), n+h prime for h in H} ~ series * Li_k(x) (product over l < 2e4)."""
    k = len(H); S = 1.0 / q
    for l in PR:
        if q % l == 0:
            f = 1.0 if all((a + h) % l for h in H) else 0.0
        else:
            f = 1.0 - len({h % l for h in H}) / l
        S *= f / (1 - 1 / l) ** k
        if S == 0: return 0.0
    return S
def Li(k, x, n=4000):
    lo, hi = math.log(2), math.log(x); s = 0.0
    for i in range(n):  # integral of e^u / u^k du, midpoint rule in u = log t
        u = lo + (i + .5) * (hi - lo) / n; s += math.exp(u) / u ** k
    return s * (hi - lo) / n
X = 1e12; LI = {k: Li(k, X) for k in range(2, 14)}
def hl_gap(q, a, g):
    inner = [j for j in range(2, g, 2)]; tot = 0.0
    for r in range(len(inner) + 1):
        for T in itertools.combinations(inner, r):
            s = series(q, a, (0, g) + T)
            if s: tot += (-1) ** r * s * LI[r + 2]
    return tot
print("\n(B) HL prediction (all orders, inclusion–exclusion) of consecutive pairs with gap g below 1e12, q = 5")
print("    cell (1,2) vs its mirror (3,4) vs the translate (2,3); all have gaps g = 1 mod 5")
for g in [6, 16]:
    v = [hl_gap(5, a, g) for a in (1, 3, 2)]
    print(f"  g = {g:2d}:  (1,2) {v[0]:.6e}   (3,4) {v[1]:.6e}   (2,3) {v[2]:.6e}   mirror ratio {v[1]/v[0]:.12f}   translate ratio {v[2]/v[0]:.4f}")
print("    q = 9: cell (1,4) vs translates (4,7), (7,1) and mirror (5,8), gaps g = 3 mod 9")
for g in [12]:
    v = [hl_gap(9, a, g) for a in (1, 4, 7, 5)]
    print(f"  g = {g:2d}:  " + "   ".join(f"{c} {w:.6e}" for c, w in zip(['(1,4)', '(4,7)', '(7,1)', '(5,8)'], v)))
