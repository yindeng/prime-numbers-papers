"""Referee R4: own test of Lemma K (inequality (K)) for l = 3, 4 -- the cases used in Lemma mw:lem:cov and not
covered by tests/test_lemmaK.py (which stops at l = 3 and q <= 1e6).  The shape used in the paper is
q0 ~ N (to within powers of lambda), q_i <= N/lambda^13.  NOTE: at any accessible size the right side of (K)
with l = 4 exceeds the trivial bound N+1 unless every K_i >= 2^16 and Lambda*(...) < 2^-16, so this is a
consistency check only; it cannot confirm the saving.  We therefore also print |S|/N to show the true cancellation."""
import math, cmath, random
from math import gcd
random.seed(4)
def primes_upto(n):
    s = bytearray([1])*(n+1); s[0:2] = b"\0\0"
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = bytearray(len(s[i*i::i]))
    return [i for i in range(3, n+1) if s[i]]
P = primes_upto(200000)
def omega(n):
    c = 0; d = 3
    while d*d <= n:
        if n % d == 0:
            c += 1
            while n % d == 0: n //= d
        d += 2
    return c + (1 if n > 1 else 0)
def S_prefixes(a, q, lo, N):
    s = 0j; mx = 0.0
    for n in range(lo, lo+int(N)+1):
        if gcd(n, q) == 1:
            s += cmath.exp(2j*math.pi*((a*pow(n, -1, q)) % q)/q)
        mx = max(mx, abs(s))
    return abs(s), mx
def boundK(qs, a, N):
    l = len(qs)-1; q0 = qs[0]
    Ks = [None]+[math.floor(N/qi) for qi in qs[1:]]
    if min(Ks[1:]) < 1: return None
    cl = 2**(1.5*l+1)
    Lam = cl**omega(q0)*math.sqrt(gcd(a, q0))*(1+math.log(q0))
    diag = 2*sum(N*Ks[l-j+1]**(-2.0**(-j)) for j in range(1, l+1))
    return diag + 2*N*(Lam*(math.sqrt(q0)/N + 1/math.sqrt(q0)))**(2.0**(-l)), diag
worst = {3: 0, 4: 0}; cases = {3: 0, 4: 0}; nontrivial = 0
rows = []
for trial in range(400):
    l = random.choice([3, 4])
    N = random.choice([3000, 10000, 30000])
    # q0 ~ N (prime or product of two primes), q_i small primes or 1
    if random.random() < .5: q0 = random.choice([p for p in P if N/3 < p < 3*N])
    else:
        p1 = random.choice([p for p in P if p < 60]); q0 = p1*random.choice([p for p in P if N/(3*p1) < p < 3*N/p1 and p != p1])
    small = [p for p in P if p < N/8 and q0 % p != 0]
    qs = [q0]; used = set()
    for i in range(l):
        if random.random() < .2: qs.append(1); continue
        p = random.choice([x for x in small[:40] if x not in used] if random.random() < .7 else [x for x in small if x not in used]); used.add(p); qs.append(p)
    q = 1
    for x in qs: q *= x
    a = random.choice([1, 2, 3, q0, qs[1], random.randrange(1, q)])
    lo = random.randrange(1, q)
    bd = boundK(qs, a, N)
    if bd is None: continue
    s, mx = S_prefixes(a, q, lo, N)
    worst[l] = max(worst[l], mx/bd[0]); cases[l] += 1
    if bd[0] < N: nontrivial += 1
    if trial < 12: rows.append((l, N, qs, a % q, mx/N, bd[0]/N, bd[1]/N))
print("Lemma K (K), max over prefixes of |S| / right side:")
for l in (3, 4): print("  l=%d: %d cases, worst ratio %.4f (must be <= 1)" % (l, cases[l], worst[l]))
print("  cases in which the right side of (K) is below the trivial bound N: %d" % nontrivial)
print("  sample (l, N, [q0..ql], a, max|S|/N, bound/N, diagonal part/N):")
for r in rows: print("   ", r[0], r[1], r[2], r[3], "%.4f  %.3f  %.3f" % r[4:])
