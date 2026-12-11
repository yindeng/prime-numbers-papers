"""Brute-force tests of Lemma 'local' (complete sums W(alpha,beta;p;T)), Lemma 'degen', and of the
cited Weil lemma for random rational functions over small F_p."""
import sys, random, itertools, math
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import primes_upto

rng = random.Random(20261010)

def Wtable(p, T):
    """matrix W[alpha, beta] for all alpha, beta mod p; brute force with FFT in m."""
    inv = [0] * p
    for x in range(1, p): inv[x] = pow(x, -1, p)
    ok = np.ones(p, bool); R = np.zeros(p, np.int64)
    for (t, ep) in T:
        for m in range(p):
            x = (m + t) % p
            if x == 0: ok[m] = False
            else: R[m] += ep * inv[x]
    R %= p
    al = np.arange(p)[:, None]
    g = np.exp(2j * np.pi * ((al * R[None, :]) % p) / p) * ok[None, :]
    # W(alpha,beta) = sum_m g(m) e(beta m/p) = p * ifft
    return np.fft.ifft(g, axis=1) * p, ok, R

def cvec(p, T):
    c = [0] * p
    for (t, ep) in T: c[t % p] += ep
    return [x % p for x in c]

def check_family(p, T, stats, tag):
    D = len(T)
    c = cvec(p, T)
    degen = all(x == 0 for x in c)
    W, ok, R = Wtable(p, T)
    aW = np.abs(W)
    u = len(set(t % p for t, _ in T)); v = sum(1 for x in c if x)
    # (i): degenerate  <=>  R == 0 as rational function.  Function-level check where meaningful:
    if degen:
        assert all(R[m] == 0 for m in range(p) if ok[m]), ("degenerate but R != 0", p, T)
    # (ii)
    assert aW.max() <= p + 1e-9
    # (iii)
    bnd = 2 * D * math.sqrt(p)
    mask = np.zeros((p, p), bool)
    mask[:, 1:] = True                      # p does not divide beta
    if not degen: mask[1:, 0] = True        # beta = 0, alpha != 0, nondegenerate
    worst = aW[mask].max() / bnd if mask.any() else 0
    if worst > stats.get(tag, (0,))[0]:
        stats[tag] = (worst, p, list(T))
    assert worst <= 1 + 1e-9, ("Lemma local (iii) FAILS", p, T, worst)
    # sharper bounds actually proved: 2v' sqrt p + (u-v'),  (2v-2) sqrt p + 1 + (u-v)
    for alpha in range(p):
        vp = v if alpha else 0
        b1 = 2 * vp * math.sqrt(p) + (u - vp)
        assert aW[alpha, 1:].max() <= b1 + 1e-7, ("sharp bound beta!=0 fails", p, T, alpha)
        if alpha and not degen:
            b0 = (2 * v - 2) * math.sqrt(p) + 1 + (u - v)
            assert aW[alpha, 0] <= b0 + 1e-7, ("sharp bound beta=0 fails", p, T, alpha)
    # degenerate, beta = 0: W = p - u exactly
    if degen:
        assert np.allclose(W[:, 0], p - u), ("degenerate beta=0 value", p, T)
    return degen

def main():
    stats = {}
    # ---- A. random shift families (repetitions allowed, including D >= p) ----
    n = 0
    for p in primes_upto(61):
        for D in range(1, 9):
            for _ in range(40 if p < 30 else 12):
                T = [(rng.randrange(-3 * p, 3 * p), rng.choice([1, -1])) for _ in range(D)]
                if rng.random() < .3:   # force coincidences / cancellations
                    t0, e0 = T[0]; T[-1] = (t0 + p * rng.randrange(-2, 3), -e0 if rng.random() < .7 else e0)
                check_family(p, T, stats, 'random'); n += 1
    # families with c_tau = p (nonzero integer, zero mod p)
    for p in [2, 3, 5]:
        T = [(1, 1)] * p
        assert check_family(p, T, stats, 'random') is True
    print("A. random families tested:", n, " worst |W|/(2D sqrt p) =", stats['random'][0], "at p=%d T=%s" % stats['random'][1:])

    # ---- B. iterated-difference families: exhaustive in (h_1..h_l) mod p ----
    for l in range(1, 5):
        worstW = (0, None); cnt = 0
        for p in primes_upto(23 if l <= 2 else (13 if l == 3 else 11)):
            for h in itertools.product(range(p), repeat=l):
                if list(h) != sorted(h): continue    # symmetric in h
                T = []
                for A in itertools.product([0, 1], repeat=l):
                    T.append((sum(hh for hh, aa in zip(h, A) if aa), (-1) ** sum(A)))
                degen = check_family(p, T, stats, 'iter%d' % l); cnt += 1
                pred = (math.prod(h) % p == 0) or (p <= l)
                assert degen == pred, ("Lemma degen FAILS", l, p, h, degen, pred)
                if not degen:
                    W, ok, R = Wtable(p, T)
                    r = np.abs(W[1:, :]).max() / math.sqrt(p)
                    if r > worstW[0]: worstW = (r, (p, h))
        print("B. l=%d: %d tuples, Lemma degen criterion exact; max |W|/sqrt p (nondeg, p∤alpha) = %.4f at %s; claimed constant 2^(l+1)=%d; blueprint 2^l+1=%d"
              % (l, cnt, worstW[0], worstW[1], 2 ** (l + 1), 2 ** l + 1))

    # ---- C. larger primes, l=1,2: size of |W|/sqrt p (random h), incl. p=103 claim ----
    for l in (1, 2, 3):
        worst = (0, None)
        for p in [101, 103, 107, 211, 307, 401, 499]:
            for _ in range(60 if l == 1 else 25):
                h = [rng.randrange(1, p) for _ in range(l)]
                T = []
                for A in itertools.product([0, 1], repeat=l):
                    T.append((sum(hh for hh, aa in zip(h, A) if aa), (-1) ** sum(A)))
                W, ok, R = Wtable(p, T)
                r = np.abs(W[1:, :]).max() / math.sqrt(p)
                if r > worst[0]: worst = (r, (p, h))
                assert r <= 2 ** (l + 1) + 1e-9
        print("C. l=%d large p: max |W|/sqrt p = %.4f at %s (bound %d)" % (l, worst[0], worst[1], 2 ** (l + 1)))
    # explicit p = 103, l = 1, all h
    p = 103; best = 0
    for h in range(1, p):
        W, ok, R = Wtable(p, [(0, 1), (h, -1)])
        best = max(best, np.abs(W[1:, :]).max() / math.sqrt(p))
    print("   p=103, l=1: max over h, alpha!=0, beta of |W|/sqrt p = %.4f  (so (2^l+1)=3 is violated: %s)" % (best, best > 3))

    # ---- D. the cited Weil lemma itself, random f = P/Q0 over small F_p ----
    from sympy import Poly, symbols, GF, gcd as sgcd
    X = symbols('X')
    worst = (0, None); nt = 0
    for p in [3, 5, 7, 11, 13, 17]:
        for _ in range(250):
            dP = rng.randrange(0, 5); dQ = rng.randrange(0, 4)
            P = Poly([rng.randrange(1, p)] + [rng.randrange(p) for _ in range(dP)], X, modulus=p)
            Q0 = Poly([1] + [rng.randrange(p) for _ in range(dQ)], X, modulus=p)
            if not sgcd(P, Q0).is_one: continue
            dP, dQ = P.degree(), Q0.degree()
            # number of distinct zeros of Q0 in the algebraic closure = deg of squarefree part
            s = Q0.sqf_part().degree() if dQ > 0 else 0
            # sufficient condition for "not h^p - h": some pole order (incl. infinity) prime to p, or
            # (no poles => constant, skip).  Pole orders at finite places: multiplicities in Q0.
            orders = [m for (_, m) in Q0.sqf_list()[1]] if dQ > 0 else []
            if dP > dQ: orders.append(dP - dQ)
            if not orders or all(o % p == 0 for o in orders): continue
            tot = 0j
            for x in range(p):
                qv = Q0.eval(x) % p
                if qv == 0: continue
                fv = (P.eval(x) * pow(int(qv), -1, p)) % p
                tot += np.exp(2j * np.pi * int(fv) / p)
            if dP <= dQ: bound = (max(dP, dQ) + s - 2) * math.sqrt(p) + 1
            else: bound = (max(dP, dQ) + s + 1 - 2) * math.sqrt(p)
            nt += 1
            r = abs(tot) / bound if bound > 0 else (0 if abs(tot) < 1e-9 else float('inf'))
            if r > worst[0]: worst = (r, (p, P.all_coeffs(), Q0.all_coeffs()))
            assert abs(tot) <= bound + 1e-7, ("cited Weil lemma violated?", p, P, Q0, abs(tot), bound)
    print("D. cited Weil lemma (as stated in the draft): %d random f tested, worst |sum|/bound = %.4f at %s" % (nt, worst[0], worst[1]))
    # Hypothesis must be over the algebraic closure: f = c constant in F_p^*, h in F_p(X) cannot give c,
    # the bound would read (0+0-2) sqrt p + 1 < 0 while the sum is p.
    print("   note: for constant f=c!=0 the formula gives", (0 + 0 - 2) * math.sqrt(7) + 1, "<0 at p=7; excluded only if h ranges over Fpbar(X)")
    for k, vv in stats.items():
        print("worst ratio |W|/(2D sqrt p) [%s]: %.4f  (p=%d)" % (k, vv[0], vv[1]))

main()
