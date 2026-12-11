"""Independent numerical tests of Lemma D (eq:diff), of every intermediate inequality in the proof of Lemma K
(eq:onestep, eq:rec, eq:unroll, eq:Skappa1+eq:What, eq:gcdavg, the bound for B_l), and of the final (K*), (K)."""
import sys, random, math, itertools
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from common import factor, omega, U, S as S_slow, e, ints_in
from math import gcd, log, sqrt, floor

rng = random.Random(4242)
ODDP = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113]
MODE = sys.argv[1] if len(sys.argv) > 1 else 'all'

# ------------------------------------------------------------------ fast S via CRT over primes
def modpow(x, k, q):
    x = x % q; r = np.ones_like(x)
    while k:
        if k & 1: r = (r * x) % q
        x = (x * x) % q
        k >>= 1
    return r

def F_values(a, q, n):
    """1_{(n,q)=1} e(a nbar/q), q squarefree, via CRT prime by prime (independent check of Lemma crt)."""
    n = np.asarray(n, dtype=np.int64)
    ph = np.zeros(n.shape); mask = np.ones(n.shape, bool)
    for p in factor(q):
        ap = (a * pow(q // p, -1, p)) % p
        x = n % p
        mask &= x != 0
        ph += ((ap * modpow(x, p - 2, p)) % p) / p
    return np.where(mask, np.exp(2j * np.pi * ph), 0)

def S_fast(a, q, A, B, chunk=2_000_000):
    tot = 0j
    for s in range(A, B + 1, chunk):
        tot += F_values(a, q, np.arange(s, min(B, s + chunk - 1) + 1, dtype=np.int64)).sum()
    return tot

class Prefix:
    def __init__(self, a, q):
        self.q = q
        f = F_values(a, q, np.arange(q, dtype=np.int64))
        self.P = np.concatenate([[0], np.cumsum(f)]); self.full = self.P[q]
    def upto(self, x):
        k, r = np.divmod(np.asarray(x, dtype=np.int64), self.q)
        return k * self.full + self.P[r]

def U_fast(a, Q, T, A, B):
    """U(a;Q;T;{A..B}) vectorised, prime by prime (Q squarefree)."""
    if B < A: return 0j
    m = np.arange(A, B + 1, dtype=np.int64)
    ph = np.zeros(m.shape); mask = np.ones(m.shape, bool)
    for p in factor(Q):
        ap = (a * pow(Q // p, -1, p)) % p
        R = np.zeros(m.shape, np.int64)
        for (t, ep) in T:
            x = (m + t) % p
            mask &= x != 0
            R += ep * modpow(x, p - 2, p)
        ph += ((ap * (R % p)) % p) / p
    return (np.exp(2j * np.pi * ph) * mask).sum()

def rhs(a, qs, N, star=True):
    """right sides of (K*) / (K); qs = [q0, q1, ..., ql]"""
    l = len(qs) - 1; q0 = qs[0]
    Ks = [None] + [floor(N / qi) for qi in qs[1:]]
    assert all(k >= 1 for k in Ks[1:])
    diag = 2 * sum(N * Ks[l - j + 1] ** (-2.0 ** (-j)) for j in range(1, l + 1))
    cl = 2 ** (1.5 * l + 1); g = gcd(a, q0)
    if star:
        br = 0.5 * cl ** omega(q0) * sqrt(g) * (1 / sqrt(q0) + sqrt(q0) * (1 + log(q0)) / N)
    else:
        br = cl ** omega(q0) * sqrt(g) * (1 + log(q0)) * (sqrt(q0) / N + 1 / sqrt(q0))
    return diag + 2 * N * br ** (2.0 ** (-l)), diag

def split(primes, l, allow_one=True):
    while True:
        qs = [1] * (l + 1)
        for p in primes: qs[rng.randrange(l + 1)] *= p
        if allow_one or all(x > 1 for x in qs): return qs

# ------------------------------------------------------------------ C1: Lemma D
def test_lemma_D(ntests=400):
    worst = (0, None)
    for _ in range(ntests):
        k = rng.randrange(1, 4)
        ps = rng.sample(ODDP[:9], k)
        Qp, q = split(ps, 1)
        Q = Qp * q
        D = rng.choice([1, 1, 2, 3, 4])
        T = [(rng.randrange(-40, 40), rng.choice([1, -1])) for _ in range(D)]
        a = rng.choice([0, 1, rng.randrange(1, 3 * Q)])
        Kmax = rng.randrange(1, 12)
        N = q * Kmax * rng.uniform(1, 1.5) * rng.choice([1, 1, 3])
        if N < 1: N = 1.0
        K = rng.randrange(1, floor(N / q) + 1)
        cnt = rng.randrange(0, floor(N) + 2)      # #J <= N+1
        A = rng.randrange(-100, 100); B = A + cnt - 1
        lhs = abs(U(a, Q, T, A, B)) ** 2
        aq = (a * pow(q, -1, Qp)) % Qp if Qp > 1 else 0
        tot = 0.0
        for kap in range(-K + 1, K):
            if kap == 0: continue
            Tk = T + [(t + kap * q, -ep) for (t, ep) in T]
            Ak, Bk = max(A, A - kap * q), min(B, B - kap * q)
            tot += (1 - abs(kap) / K) * abs(U(aq, Qp, Tk, Ak, Bk))
        r = 4 * N * N / K + 2 * N / K * tot
        ratio = lhs / r
        if ratio > worst[0]: worst = (ratio, (Qp, q, a, T, N, K, A, B))
        assert ratio <= 1 + 1e-9, ("Lemma D FAILS", Qp, q, a, T, N, K, A, B, lhs, r)
        # blueprint variant 2N^2/K without Fejer weights: record whether it can fail (it should, cf. Remark)
    print("C1 Lemma D: %d random cases, worst LHS/RHS = %.4f at (Q',q,a,T,N,K,A,B)=%s" % (ntests, worst[0], worst[1]))
    # the sharpness example of Remark (a)
    print("   remark (a): Q=1,J={0,1},N=K=1: LHS=%.1f RHS=%.1f" % (abs(U(0, 1, [(0, 1)], 0, 1)) ** 2, 4.0))

# ------------------------------------------------------------------ C2: the whole chain of the proof
def chain(a, qs, N, A, B, verbose=False):
    """returns dict of worst ratios for each intermediate inequality"""
    l = len(qs) - 1; q = math.prod(qs)
    Ks = [None] + [floor(N / qi) for qi in qs[1:]]
    def w1(j, x):
        K = Ks[j]
        return (1 - abs(x) / K) / K if 0 < abs(x) < K else 0.0
    out = {}
    # level i: kappa indexed by l, l-1, ..., l-i+1 ; store as tuple in that order
    def data(kappa):
        i = len(kappa)
        Qi = math.prod(qs[: l - i + 1]); ri = math.prod(qs[l - i + 1:])
        ai = (a * pow(ri, -1, Qi)) % Qi if Qi > 1 else 0
        idx = list(range(l, l - i, -1))
        T = []; lo, hi = A, B
        for sub in itertools.product([0, 1], repeat=i):
            t = sum(kappa[u] * qs[idx[u]] for u in range(i) if sub[u])
            T.append((t, (-1) ** sum(sub)))
            lo = max(lo, A - t); hi = min(hi, B - t)
        return ai, Qi, T, lo, hi
    Sval = {}
    def Sk(kappa):
        if kappa not in Sval:
            ai, Qi, T, lo, hi = data(kappa)
            Sval[kappa] = abs(U_fast(ai, Qi, T, lo, hi))
            if rng.random() < 0.01 and (hi - lo) * len(T) < 20000:
                assert abs(Sval[kappa] - abs(U(ai, Qi, T, lo, hi))) < 1e-6
        return Sval[kappa]
    levels = [[()]]
    for i in range(l):
        j = l - i
        levels.append([k + (x,) for k in levels[-1] for x in range(-Ks[j] + 1, Ks[j]) if x != 0])
    wt = lambda kappa: math.prod(w1(l - u, kappa[u]) for u in range(len(kappa)))
    # onestep
    r1 = 0
    for i in range(l):
        j = l - i
        for kappa in levels[i]:
            lhs = Sk(kappa) ** 2
            r = 4 * N * N / Ks[j] + 2 * N * sum(w1(j, x) * Sk(kappa + (x,)) for x in range(-Ks[j] + 1, Ks[j]) if x)
            r1 = max(r1, lhs / r)
    out['onestep'] = r1
    Bv = [sum(wt(k) * Sk(k) ** 2 for k in levels[i]) for i in range(l + 1)]
    out['rec'] = max(Bv[i] / (4 * N * N / Ks[l - i] + 2 * N * sqrt(Bv[i + 1])) for i in range(l))
    ru = 0
    for i in range(l + 1):
        r = 2 * sum(N * Ks[l - i - jj + 1] ** (-2.0 ** (-jj)) for jj in range(1, l - i + 1)) + 2 * N * (sqrt(Bv[l]) / (2 * N)) ** (2.0 ** (-(l - i)))
        if r == 0:
            assert Bv[i] == 0
        else:
            ru = max(ru, sqrt(Bv[i]) / r)
    out['unroll'] = ru
    # step 4: every fully differenced sum
    q0 = qs[0]; r4 = 0
    for kappa in levels[l]:
        g = gcd(a * math.prod(kappa), q0)
        bound = (N / q0 + 1 + log(q0)) * 2 ** ((l + 1) * omega(q0)) * sqrt(q0) * sqrt(g)
        r4 = max(r4, Sk(kappa) / bound)
        g2 = gcd(a, q0) * math.prod(gcd(x, q0) for x in kappa)
        assert g <= g2
    out['step4'] = r4
    cl = 2 ** (1.5 * l + 1)
    out['Bl'] = Bv[l] / (cl ** (2 * omega(q0)) * gcd(a, q0) * q0 * (N / q0 + 1 + log(q0)) ** 2)
    out['final*'] = Sk(()) / rhs(a, qs, N, True)[0]
    out['final'] = Sk(()) / rhs(a, qs, N, False)[0]
    return out

def test_chain():
    for l in (1, 2, 3, 4):
        worst = {}; n = 0; nfull = 0
        ntests = {1: 300, 2: 150, 3: 60, 4: 24}[l]
        Kcap = {1: 40, 2: 12, 3: 6, 4: 4}[l]
        tries = 0
        while n < ntests:
            tries += 1
            k = rng.randrange(1, 6)
            ps = rng.sample(ODDP[:12], k)
            qs = split(ps, l)
            if rng.random() < .5:
                # comparable q_i (i>=1) so that all K_i >= 2 is possible with small K
                base = rng.choice([1, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 35, 37, 39, 41, 43, 47, 51, 55])
                cands = [x for x in range(base, 2 * base + 2) if x % 2 and all(x % (p * p) for p in (3, 5, 7, 11))]
                qs = [qs[0]] + [rng.choice(cands) for _ in range(l)]
                if any(gcd(x, y) != 1 for x, y in itertools.combinations(qs, 2)): continue
            mq = max(qs[1:])
            N = mq * rng.uniform(1, Kcap)
            N = max(N, 1.0)
            if rng.random() < .3: N = float(math.ceil(N))
            Ks = [floor(N / x) for x in qs[1:]]
            if max(Ks) > 3 * Kcap or math.prod(2 * K - 1 for K in Ks) * N * 2 ** l * (1 + omega(math.prod(qs))) > 4e7: continue
            if min(Ks) < 2 and rng.random() < .8: continue
            q = math.prod(qs)
            a = rng.choice([0, 1, 1, 2, rng.randrange(1, 5 * q + 5), rng.randrange(1, 5 * q + 5), rng.choice(factor(q) or [1]) * rng.randrange(1, 9), qs[0]])
            L = N if rng.random() < .6 else rng.uniform(0, N)
            lo = rng.uniform(-2 * q, 2 * q)
            if rng.random() < .5: lo = float(round(lo))
            A, B = ints_in(lo, lo + L, rng.random() < .7, rng.random() < .7)
            out = chain(a, qs, N, A, B); n += 1
            nfull += min(Ks) >= 2
            for kk, v in out.items():
                if v > worst.get(kk, (0,))[0]: worst[kk] = (v, (a, qs, round(N, 3), A, B))
                assert v <= 1 + 1e-9, ("FAIL in proof chain", kk, l, a, qs, N, A, B, v)
        print("C2 l=%d: %d configs (%d with all K_i>=2); worst ratios LHS/RHS: " % (l, n, nfull) + ", ".join("%s=%.4f" % (kk, worst[kk][0]) for kk in worst), flush=True)
        for kk in ('onestep', 'step4', 'Bl', 'final*'):
            if kk in worst: print("      %s worst at (a,[q0..ql],N,A,B)=%s" % (kk, worst[kk][1]))

def test_gcdavg():
    worst = 0
    for q0 in [1, 3, 5, 15, 21, 105, 1155, 15015, 255255]:
        ds = [d for d in range(1, q0 + 1) if q0 % d == 0] if q0 < 20000 else None
        for K in list(range(1, 400)) + [1000, 4096, 15015, 30031]:
            x = np.arange(1, K)
            s = 2 * ((1 - x / K) / K * np.gcd(x, q0)).sum()
            if ds:
                tgt = sum(math.prod(1 - 1 / p for p in factor(d)) for d in ds)
            else:
                tgt = math.prod(2 - 1 / p for p in factor(q0))
            worst = max(worst, s / tgt)
            assert s <= tgt + 1e-9 <= 2 ** omega(q0) + 1e-9
    print("C2' eq:gcdavg: worst LHS / sum_{d|q0} phi(d)/d = %.4f" % worst)

# ------------------------------------------------------------------ C3: final inequality, worst over all intervals
def test_final():
    res = {}
    for nfac in (2, 3, 4, 5):
        for l in (1, 2, 3, 4):
            worst = (0, None); worstK = (0, None); nontriv = 0; n = 0; worst_nt = (0, None)
            tries = 0
            while n < (40 if nfac <= 3 else (24 if nfac == 4 else 10)) and tries < 5000:
                tries += 1
                ps = rng.sample(ODDP[: {2: 29, 3: 20, 4: 12, 5: 9}[nfac]], nfac)
                q = math.prod(ps)
                if q > 1_500_000: continue
                qs = split(ps, l)
                mq = max(qs[1:])
                N = mq * rng.choice([1.0, rng.uniform(1, 2), rng.uniform(1, 40), rng.uniform(1, 400)])
                N = max(N, 1.0)
                if N > 3 * q: continue
                if rng.random() < .4: N = float(math.ceil(N))
                fs = ps
                a = rng.choice([0, 1, 1, rng.randrange(1, 5 * q), rng.randrange(1, 5 * q), rng.choice(fs) * rng.randrange(1, 9), qs[0], q])
                pf = Prefix(a, q)
                R, diag = rhs(a, qs, N, True); RK, _ = rhs(a, qs, N, False)
                assert R <= RK * (1 + 1e-12)
                Mmax = floor(N) + 1
                Ms = range(1, Mmax + 1) if q * Mmax <= 4e7 else sorted(set([Mmax, Mmax - 1, 1, 2] + [rng.randrange(1, Mmax + 1) for _ in range(int(4e7 // q))]))
                Astart = np.arange(q, dtype=np.int64); best = 0.0
                for M in Ms:
                    best = max(best, np.abs(pf.upto(Astart + M) - pf.P[:q]).max())
                n += 1
                ratio = best / R
                if ratio > worst[0]: worst = (ratio, (a, qs, round(N, 3)))
                if best / RK > worstK[0]: worstK = (best / RK, (a, qs, round(N, 3)))
                if R < N:
                    nontriv += 1
                    if ratio > worst_nt[0]: worst_nt = (ratio, (a, qs, round(N, 3)))
                assert ratio <= 1 + 1e-9, ("(K*) FAILS", a, qs, N, best, R)
            res[(nfac, l)] = (n, worst, worstK, nontriv, worst_nt)
            print("C3 omega(q)=%d l=%d: %d configs (max over all intervals of length<=N), worst |S|/RHS(K*)=%.4f at %s; worst |S|/RHS(K)=%.4f; RHS(K*)<N in %d configs%s"
                  % (nfac, l, n, worst[0], worst[1], worstK[0], nontriv, (" (worst there %.4f)" % worst_nt[0]) if nontriv else ""), flush=True)
    return res

def test_big():
    """regime where (K*) is non-trivial (RHS < N): needs big q0 and N."""
    print("C4 non-trivial regime (RHS(K*) < N), direct summation:")
    cases = [
        # (qs, N)
        ([10007, 101], 1.0e6), ([10007, 1009], 1.0e6), ([100003, 1009], 3.0e6), ([100003, 10007], 5.0e6),
        ([1000003, 10007], 2.0e7), ([10007 * 3, 1009], 3.0e6), ([1000003, 3 * 5 * 7 * 11 * 13], 2.0e7),
        ([1000003, 1009, 10007], 2.0e7), ([4000037, 101, 1009], 3.0e7), ([1000003, 1, 10007], 2.0e7),
    ]
    worst = (0, None)
    for qs, N in cases:
        q = math.prod(qs)
        for a in [1, rng.randrange(2, q), qs[0] * rng.randrange(1, 50) + 0]:
            if a % qs[0] == 0 and len(cases) and False: pass
            R, diag = rhs(a, qs, N, True); RK, _ = rhs(a, qs, N, False)
            best = 0
            for _ in range(3):
                A = rng.randrange(0, min(q, 10 ** 15)); L = rng.choice([N, N, rng.uniform(N / 3, N)])
                s = abs(S_fast(a, q, A, A + int(L)))
                best = max(best, s)
            print("   qs=%s N=%.3g a=%d (a,q0)=%d: max|S|=%.1f  RHS(K*)=%.4g (=%.3f N)  RHS(K)=%.4g  diag part=%.4g  ratio=%.5f"
                  % (qs, N, a, gcd(a, qs[0]), best, R, R / N, RK, diag, best / R), flush=True)
            if best / R > worst[0]: worst = (best / R, (qs, N, a))
            assert best <= R
    print("   worst ratio in non-trivial regime: %.5f at %s" % worst)

def test_step4():
    """eq:Skappa1 + eq:What alone, q0 > 1 (including 3 | q0 with l >= 3, i.e. the case p <= l)."""
    for l in (1, 2, 3, 4):
        worst = (0, None); worst3 = (0, None); n = 0
        for _ in range(1500):
            k = rng.randrange(1, 4)
            ps = rng.sample(ODDP[:8], k)
            if rng.random() < .5 and 3 not in ps: ps[0] = 3
            q0 = math.prod(ps)
            rest = [p for p in ODDP[:14] if p not in ps]
            qj = [rng.choice([1, rng.choice(rest), rng.choice(rest) * rng.choice(rest)]) for _ in range(l)]
            qj = [x if all(x % (p * p) for p in rest) else 1 for x in qj]
            kap = [rng.choice([-1, 1]) * rng.randrange(1, 60) for _ in range(l)]
            if rng.random() < .3: kap[0] = rng.choice(ps) * rng.choice([1, -1, 2])
            a = rng.choice([1, 1, rng.randrange(1, 10 * q0), rng.choice(ps) * rng.randrange(1, 7), 0])
            T = []
            for sub in itertools.product([0, 1], repeat=l):
                T.append((sum(kap[u] * qj[u] for u in range(l) if sub[u]), (-1) ** sum(sub)))
            N = rng.choice([1.0, rng.uniform(1, q0), rng.uniform(1, 5 * q0)])
            M = rng.randrange(0, floor(N) + 2); A = rng.randrange(-500, 500)
            val = abs(U_fast(a, q0, T, A, A + M - 1))
            g = gcd(a * math.prod(kap), q0)
            bound = (N / q0 + 1 + log(q0)) * 2 ** ((l + 1) * omega(q0)) * sqrt(q0) * sqrt(g)
            n += 1
            r = val / bound
            if r > worst[0]: worst = (r, (a, q0, qj, kap, round(N, 2), M))
            if q0 % 3 == 0 and l >= 3 and g % 3 and r > worst3[0]: worst3 = (r, (a, q0, qj, kap, round(N, 2), M))
            assert r <= 1 + 1e-9, ("step 4 FAILS", l, a, q0, qj, kap, N, M, val, bound)
        print("C2'' step 4, l=%d, q0>1: %d cases, worst |S(kappa)|/bound = %.4f at (a,q0,[q_j],kappa,N,M)=%s%s"
              % (l, n, worst[0], worst[1], ("; with 3|q0, 3∤a*kappa (case p<=l): %.4f" % worst3[0]) if l >= 3 else ""))

if MODE in ('all', 'D'): test_lemma_D()
if MODE in ('all', 'step4'): test_step4()
if MODE in ('all', 'chain'): test_gcdavg(); test_chain()
if MODE in ('all', 'final'): test_final()
if MODE in ('all', 'big'): test_big()
