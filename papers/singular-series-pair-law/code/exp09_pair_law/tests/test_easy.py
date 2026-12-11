"""Numerical sanity checks for tex/setup.tex and tex/easy.tex  (reduced setting, truncated prime set).

 (i)   facts (E1)-(E4) about E(x;n) on random (x, n, H), H real (rational) >= 1, in exact arithmetic;
 (ii)  on a truncated prime set (odd primes <= y, y = 19/23/29) and several (delta, H, Lm, Lp, Z0):
       the indicator expansions, mean one, the formulas for m_0, m_1, the class-average lemma, the exact
       cancellations for pure triples, and the explicit (pre-asymptotic) inequalities behind (C1), (C2), (C3);
 (iii) the decomposition of the final proposition, exactly (Fractions): sum_h w rho  =  2(1-C)E(0;1)
       + C * [ S1 + (four region sums) + (discarded class averages) + S2 ].

All arithmetic in parts (ii), (iii) is exact rational arithmetic; inequalities are checked exactly.
The theorems of easy.tex are uniform in the truncation parameter y, so with y = 19, 23, 29 the checks below
are literal instances of the statements (they do not test the asymptotic evaluations by Lemma "major").

Dictionary with the tex files:
  eps(m)                         epsilon(m), eq. (rs:eps);            Lemma rs:lem:E  = (E0)-(E4)
  Setting.avg(x, n, m)           A_bullet, eq. (rs:A);   avgbar = \bar A_bullet, eq. (rs:Abar), Lemma rs:lem:avg
  Up, Vp, Wp                     2 lambda_p, lambda_p, 4 lambda_p     (W_2, W_1, W_4 of eq. (ez:WF))
  psi, F4, F6, F8                psi, F_4 = W_4 psi, F_6, F_8         (eq. (ez:WF))
  B1 ; B2a + B2b ; B3 ; BW0+BWpm right-hand sides of Prop. ez:prop:C1, (ez:C2explicit), Prop. ez:prop:C3(ii),(iii)
Run:  python3 tests/test_easy.py          (about 1.5 minutes; no single case takes more than about 30 s)
"""
import itertools, math, random, sys, time
from fractions import Fraction as Fr
from functools import lru_cache

random.seed(20261010)
CHECKS = 0
def check(cond, msg):
    global CHECKS
    CHECKS += 1
    if not cond:
        raise AssertionError(msg)

# ----------------------------------------------------------------------------------------------------------
# the counting function
# ----------------------------------------------------------------------------------------------------------
def w(h, H):
    v = 1 - Fr(abs(h)) / H
    return v if v > 0 else Fr(0)

def N_brute(x, n, H):
    """sum_{h == x (n)} w(h), straight from the definition."""
    tot = Fr(0); h = x % n
    while h < H: tot += w(h, H); h += n
    h = x % n - n
    while h > -H: tot += w(h, H); h -= n
    return tot

def N_fast(x, n, H):
    """same, summing the two arithmetic progressions in closed form."""
    h0 = x % n
    tot = Fr(0)
    if h0 < H:
        K = math.ceil((H - h0) / Fr(n)) - 1                 # h0 + k n < H  for 0 <= k <= K
        tot += (K + 1) - (Fr((K + 1) * h0) + Fr(n * K * (K + 1), 2)) / H
    J = math.ceil((H + h0) / Fr(n)) - 1                     # j n - h0 < H  for 1 <= j <= J
    if J >= 1:
        tot += J - (Fr(n * J * (J + 1), 2) - J * h0) / H
    return tot

def frac(t): return t - math.floor(t)
def eps(m, H):
    """epsilon(m) of Lemma E, m > 0 rational."""
    m = Fr(m)
    if m <= H:
        th = frac(H / m); return th * (1 - th) * m / H
    return 1 - H / m

def test_E_facts(trials=4000):
    worst_ratio = Fr(0)
    for t in range(trials):
        kind = random.randrange(4)
        if kind == 0: H = Fr(random.randint(1, 400))
        elif kind == 1: H = Fr(random.randint(2, 801), 2)
        elif kind == 2: H = Fr(random.randint(1000, 400000), 1000)
        else: H = Fr(random.randint(1000, 3000), 1000)
        n = random.choice([random.randint(1, 12), random.randint(1, int(3 * H) + 3), random.randint(1, 60)])
        x = random.randint(-3 * n - 5, 3 * n + 5)
        Nb = N_brute(x, n, H)
        check(Nb == N_fast(x, n, H), "N_fast != N_brute at %s" % ((x, n, H),))
        E = Nb - H / n
        E0 = N_brute(0, n, H) - H / n
        # (E0) exact value at the centre
        check(E0 == eps(n, H), "E(0;n) formula fails at %s" % ((n, H),))
        # (E1)+(E2): |E(x;n)| <= E(0;n) <= min(1, n/(4H)),  E(0;n) < 1
        check(abs(E) <= E0, "|E(x;n)| <= E(0;n) fails at %s" % ((x, n, H),))
        check(E0 <= Fr(n) / (4 * H) and E0 < 1, "E(0;n) <= min(1,n/4H) fails at %s" % ((n, H),))
        if n <= H: check(E0 <= Fr(1, 4), "E(0;n) <= 1/4 for n <= H fails")
        if E0 > 0: worst_ratio = max(worst_ratio, E0 / (Fr(n) / (4 * H)))
        # minimum at the midpoint (n even: the class n/2)
        if n % 2 == 0:
            Emid = N_brute(n // 2, n, H) - H / n
            check(Emid == eps(Fr(n, 2), H) - eps(n, H), "midpoint formula fails")
            check(E >= Emid, "E(x;n) >= E(n/2;n) fails")
        # (E3)
        if n >= H:
            check(N_brute(0, n, H) == 1, "N(0;n)=1 for n>=H fails")
            check(0 <= Nb <= 1, "0<=N(x;n)<=1 for n>=H fails")
            hs = [h for h in range(-int(H) - 1, int(H) + 2) if abs(h) < H and (h - x) % n == 0]
            check(len(hs) <= 2, "at most two terms for n>=H fails")
        # one-sided sums
        pos = sum((w(k * n, H) for k in range(1, int(H // n) + 2)), Fr(0))
        check(pos <= H / (2 * n), "sum_{k>=1} w(kn) <= H/(2n) fails")
        punct = Nb - w(x, H)                                  # sum over h == x (n), h != x
        check(punct <= (2 * H + abs(x)) / n, "punctured sum <= (2H+|x|)/n fails at %s" % ((x, n, H),))
        if n >= H + abs(x): check(punct == 0, "punctured sum vanishes for n >= H+|x| fails")
    # E(0;1) = {H}(1-{H})/H
    for H in [Fr(1), Fr(3, 2), Fr(37), Fr(75, 2), Fr(2467, 5), Fr(1001, 1000)]:
        check(N_brute(0, 1, H) - H == frac(H) * (1 - frac(H)) / H, "E(0;1) formula")
    # (E4) Poisson, in floating point
    worst_tail = 0.0
    for t in range(300):
        H = random.choice([random.randint(1, 60), random.randint(2, 121) / 2, random.uniform(1, 80)])
        n = random.randint(1, int(3 * H) + 3); x = random.randint(-n, 2 * n)
        Hf = Fr(H).limit_denominator(10**9); E = float(N_brute(x, n, Hf) - Hf / n); H = float(Hf)
        def term(j):
            u = math.pi * H * j / n
            return (H / n) * (math.sin(u) / u) ** 2 * 2 * math.cos(2 * math.pi * j * x / n)
        for J in (1, 7, 50):
            part = sum(term(j) for j in range(1, J + 1))
            tail = abs(E - part); bound = 2 * n / (math.pi ** 2 * H * J)
            check(tail <= bound + 1e-9, "(E4) tail bound fails: %g > %g at %s" % (tail, bound, (x, n, H, J)))
            worst_tail = max(worst_tail, tail / bound)
        Jbig = 200000
        # vectorised partial sum up to Jbig: the remaining tail is <= 2n/(pi^2 H Jbig)
        import numpy as np
        j = np.arange(1, Jbig + 1, dtype=float); u = math.pi * H * j / n
        part = float(np.sum((H / n) * (np.sin(u) / u) ** 2 * 2 * np.cos(2 * math.pi * j * x / n)))
        check(abs(E - part) <= 2 * n / (math.pi ** 2 * H * Jbig) + 1e-9, "(E4) Poisson formula fails")
    print("(i)   E1-E4: all checks passed;  max E(0;n)/(n/4H) = %.6f (sharp constant 1/4),  max tail/bound = %.3f"
          % (float(worst_ratio), worst_tail))

# ----------------------------------------------------------------------------------------------------------
# the reduced setting on a truncated prime set
# ----------------------------------------------------------------------------------------------------------
def odd_primes_upto(y):
    return [p for p in range(3, y + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]

class Setting:
    def __init__(self, delta, y, H):
        self.delta, self.y, self.H = delta, y, Fr(H)
        self.PR = odd_primes_upto(y)
        self.loc = {}
        for p in self.PR:
            if delta % p: self.loc[p] = (Fr(p * (p - 4), (p - 2) ** 2), Fr(2, p - 4), Fr(1, p - 4))
            else:         self.loc[p] = (Fr(p * (p - 2), (p - 1) ** 2), Fr(1, p - 2), Fr(0))
        self.C = Fr(1)
        for p in self.PR: self.C *= self.loc[p][0]
        self._N = {}; self._A = {}; self._Abar = {}; self._div = {}
        self.hs = [h for h in range(-math.ceil(self.H) - 1, math.ceil(self.H) + 2) if abs(h) < self.H]
        self.wt = {h: w(h, self.H) for h in self.hs}
    # local factors straight from the definitions -------------------------------------------------------
    def g(self, p, h):
        G, a, b = self.loc[p]; d = self.delta
        if d % p: return G * (1 + a * (h % p == 0) + b * ((h - d) % p == 0) + b * ((h + d) % p == 0))
        return G * (1 + a * (h % p == 0))
    def s(self, h):
        v = Fr(1)
        for p in self.PR: v *= self.g(p, h)
        return v
    def M(self, x, h):
        v = Fr(1)
        for p in self.PR:
            gx = self.g(p, x); v *= gx if (h - x) % p == 0 else (p - gx) / (p - 1)
        return v
    def rho(self, h):
        d = self.delta
        return self.s(h) - 1 - sum(self.M(x, h) - 1 for x in (0, d, -d))
    # counting function ---------------------------------------------------------------------------------
    def N(self, x, n):
        key = (x % n, n)
        v = self._N.get(key)
        if v is None: v = self._N[key] = N_fast(x, n, self.H)
        return v
    def E(self, x, n): return self.N(x, n) - self.H / n
    # arithmetic on E -----------------------------------------------------------------------------------
    def primes_of(self, n): return [p for p in self.PR if n % p == 0]
    def divs(self, n):
        v = self._div.get(n)
        if v is None:
            ps = self.primes_of(n); v = []
            for r in range(len(ps) + 1):
                for sub in itertools.combinations(ps, r): v.append((math.prod(sub), (-1) ** r))
            self._div[n] = v
        return v
    def phi(self, n): return math.prod(p - 1 for p in self.primes_of(n))
    def avg(self, x, n, m):
        """phi(m)^{-1} sum_{f | m} mu(f) E(x; n f)."""
        key = (x, n, m); v = self._A.get(key)
        if v is None: v = self._A[key] = sum(mu * self.E(x, n * f) for f, mu in self.divs(m)) / self.phi(m)
        return v
    def avgbar(self, x, n, m):
        """phi(m)^{-1} sum_{h == x (n), (h - x, m) = 1} w(h), straight from the definition."""
        key = (x, n, m); v = self._Abar.get(key)
        if v is None:
            tot = Fr(0)
            for h in self.hs:
                if (h - x) % n == 0 and math.gcd(h - x, m) == 1: tot += self.wt[h]
            v = self._Abar[key] = tot / self.phi(m)
        return v
    def triples(self):
        """all (e1, e2, e3) in T with alpha = a(e1) b(e2) b(e3)."""
        out = [(1, 1, 1, Fr(1))]
        for p in self.PR:
            G, a, b = self.loc[p]; new = []
            for e1, e2, e3, al in out:
                new.append((e1, e2, e3, al)); new.append((e1 * p, e2, e3, al * a))
                if self.delta % p:
                    new.append((e1, e2 * p, e3, al * b)); new.append((e1, e2, e3 * p, al * b))
            out = new
        return out
    def crt(self, e1, e2, e3):
        d = self.delta; Q = e1 * e2 * e3; c = 0
        if e2 > 1: c += d * (e1 * e3) * pow(e1 * e3, -1, e2)
        if e3 > 1: c -= d * (e1 * e2) * pow(e1 * e2, -1, e3)
        c %= Q
        assert c % e1 == 0 and (c - d) % e2 == 0 and (c + d) % e3 == 0
        return c

# delta-free majorants of the weights
def Up(p): return Fr(2 * p, abs(p - 4))
def Vp(p): return Fr(p, abs(p - 4))
def Wp(p): return Fr(4 * p, abs(p - 4))

def mult(S, n, fp):
    v = Fr(1)
    for p in S.primes_of(n): v *= fp(p)
    return v

def odd_prime_divisors(n):
    n = abs(n); out = []
    while n % 2 == 0 and n > 0: n //= 2
    p = 3
    while p * p <= n:
        if n % p == 0:
            out.append(p)
            while n % p == 0: n //= p
        p += 2
    if n > 1: out.append(n)
    return out

def test_setup(delta, y, H):
    """Propositions of setup.tex: expansions, mean one, m_0 and m_1, identity (**)."""
    S = Setting(delta, y, H); PR = S.PR; d = delta; C = S.C
    T = S.triples()
    # weights bounds |a_p| <= 10/p, |b_p| <= 5/p and the majorants
    for p in PR:
        G, a, b = S.loc[p]
        check(abs(a) <= Fr(10, p) and abs(b) <= Fr(5, p), "|a_p|<=10/p, |b_p|<=5/p")
        check(p * abs(a) <= Up(p) and p * abs(b) <= Vp(p) and Up(p) + 2 * Vp(p) == Wp(p), "majorants")
        check(G * (1 + a / p + 2 * b / p) == 1, "local mean one")
        check(sum(S.g(p, c) for c in range(p)) == p, "local mean one (definition)")
    # mean one
    check(C * sum(al / (e1 * e2 * e3) for e1, e2, e3, al in T) == 1, "mean one for s")
    # pairwise coprime, and exactly those occur
    Tset = set((e1, e2, e3) for e1, e2, e3, al in T)
    P = math.prod(PR)
    Ed = [f for f, mu in S.divs(P)]
    Edp = [e for e in Ed if math.gcd(e, d) == 1]
    if len(PR) <= 5:
        cnt = sum(1 for e1 in Ed for e2 in Edp for e3 in Edp
                  if math.gcd(e1, e2) == 1 and math.gcd(e1, e3) == 1 and math.gcd(e2, e3) == 1)
        check(cnt == len(T), "T = pairwise coprime triples")
    # model coefficients m_0(e), m_1(e) by the blueprint formulas
    def m0(e):
        v = C
        for p in PR:
            G, a, b = S.loc[p]; bt = b / (p - 1)
            v *= (a - 2 * bt) if e % p == 0 else (1 + 2 * bt)
        return v
    def m1(e):
        v = C
        for p in PR:
            G, a, b = S.loc[p]; at = a / (p - 1); bt = b / (p - 1)
            if d % p == 0: v *= a if e % p == 0 else 1
            else: v *= (b - at - bt) if e % p == 0 else (1 + at + bt)
        return v
    M0 = {e: m0(e) for e in Ed}; M1 = {e: m1(e) for e in Ed}
    check(sum(M0[e] / e for e in Ed) == 1 and sum(M1[e] / e for e in Ed) == 1, "mean one for models")
    # pointwise expansions on a window of h
    for h in list(range(-40, 41)) + [random.randint(-10**6, 10**6) for _ in range(40)]:
        sh = S.s(h)
        ex = C * sum(al for e1, e2, e3, al in T if h % e1 == 0 and (h - d) % e2 == 0 and (h + d) % e3 == 0)
        check(sh == ex, "expansion of s(h) at h=%d" % h)
        check(S.M(0, h) == sum(M0[e] for e in Ed if h % e == 0), "expansion of M_0 at h=%d" % h)
        check(S.M(d, h) == sum(M1[e] for e in Ed if (h - d) % e == 0), "expansion of M_delta at h=%d" % h)
        check(S.M(-d, h) == sum(M1[e] for e in Ed if (h + d) % e == 0), "expansion of M_-delta at h=%d" % h)
    for x in (0, d, -d): check(S.s(x) == S.M(x, x), "s(x) = M_x(x)")
    # sums against w
    lhs = sum(S.wt[h] * S.rho(h) for h in S.hs)
    Hh = S.H
    check(sum(S.wt[h] * S.s(h) for h in S.hs) ==
          Hh + C * sum(al * S.E(S.crt(e1, e2, e3), e1 * e2 * e3) for e1, e2, e3, al in T), "sum w s")
    check(sum(S.wt[h] * S.M(0, h) for h in S.hs) == Hh + sum(M0[e] * S.E(0, e) for e in Ed), "sum w M_0")
    check(sum(S.wt[h] * S.M(d, h) for h in S.hs) == Hh + sum(M1[e] * S.E(d, e) for e in Ed), "sum w M_+")
    # class-average expansions of the model sums, and (**)
    tA0 = tAp = tAm = Fr(0); rhs = Fr(0)
    for e1, e2, e3, al in T:
        Q = e1 * e2 * e3; e1d = math.gcd(e1, d); e1s = e1 // e1d
        A0 = S.avg(0, e1, e2 * e3); Ap = S.avg(d, e1d * e2, e1s * e3); Am = S.avg(-d, e1d * e3, e1s * e2)
        tA0 += al * A0; tAp += al * Ap; tAm += al * Am
        if Q > 1: rhs += al * (S.E(S.crt(e1, e2, e3), Q) - A0 - Ap - Am)
    check(sum(M0[e] * S.E(0, e) for e in Ed) == C * tA0, "sum m_0 E(0;e) = C sum abb A_0")
    check(sum(M1[e] * S.E(d, e) for e in Ed) == C * tAp, "sum m_1 E(delta;e) = C sum abb A_+")
    check(sum(M1[e] * S.E(-d, e) for e in Ed) == C * tAm, "sum m_1 E(-delta;e) = C sum abb A_-")
    check(lhs == 2 * (1 - C) * S.E(0, 1) + C * rhs, "identity (**)")
    return float(lhs)

def test_easy(delta, y, H, Lm, Lp, Z0, full_bar_check=True):
    """Explicit inequalities behind (C1)-(C3) and the decomposition of the final proposition, exactly."""
    t0 = time.time()
    S = Setting(delta, y, H); PR = S.PR; d = delta; C = S.C; Hh = S.H
    Lm, Lp, Z0 = Fr(Lm), Fr(Lp), Fr(Z0)
    hyp_pure = Hh * Lp >= d                  # hypothesis of (C2)
    hyp_disj = d * Z0 * Z0 * Lm <= Hh        # hypothesis for disjointness in (C3)
    check(hyp_pure, "test parameters must satisfy H Lp >= delta")
    T = S.triples()
    lhs = sum(S.wt[h] * S.rho(h) for h in S.hs)

    S1 = Fr(0); S1signed = Fr(0)
    S2signed = Fr(0); S2_nonN_abs = Fr(0); S2_mixedN = Fr(0)
    reg = {k: Fr(0) for k in ("I0", "I+", "I-", "W")}           # kept sums
    disc = {k: Fr(0) for k in ("I0", "I+", "I-", "W")}          # discarded signed sums
    discabs = {k: Fr(0) for k in ("I0", "I+", "I-", "W")}       # discarded, absolute values
    overlaps = 0; nmid = 0; npure = [0, 0, 0]; nlarge = 0
    WA0 = Fr(0); WApm = Fr(0)
    for e1, e2, e3, al in T:
        Q = e1 * e2 * e3
        if Q == 1: continue
        e1d = math.gcd(e1, d); e1s = e1 // e1d
        r0, rp, rm = e2 * e3, e1s * e3, e1s * e2
        c = S.crt(e1, e2, e3)
        Ec = S.E(c, Q)
        A0 = S.avg(0, e1, r0); Ap = S.avg(d, e1d * e2, rp); Am = S.avg(-d, e1d * e3, rm)
        B = Ec - A0 - Ap - Am
        aal = abs(al)
        check(aal <= mult(S, e1, Up) * mult(S, e2 * e3, Vp) / Q, "|abb| <= U V V / Q")
        if Q * Lm <= Hh:                                          # ---- small Q: (C1)
            S1 += aal * (abs(Ec) + abs(A0) + abs(Ap) + abs(Am)); S1signed += al * B
            bd = Fr(Q) / (4 * Hh)
            check(abs(Ec) <= bd and abs(A0) <= bd and abs(Ap) <= bd and abs(Am) <= bd, "termwise (C1) bound")
        elif Q > Hh * Lp:                                         # ---- large Q: (C2)
            nlarge += 1
            S2signed += al * B
            Nc = S.N(c, Q)
            pure = (r0 == 1, rp == 1, rm == 1)
            check(sum(pure) <= 1, "at most one averaging modulus is 1 when Q > delta")
            # class-average lemma: A = Abar - H/Q, Abar from its definition as a sum over h
            if full_bar_check:
                Ab0 = S.avgbar(0, e1, r0); Abp = S.avgbar(d, e1d * e2, rp); Abm = S.avgbar(-d, e1d * e3, rm)
                check(A0 == Ab0 - Hh / Q and Ap == Abp - Hh / Q and Am == Abm - Hh / Q, "A = Abar - H/Q")
            else:
                Ab0, Abp, Abm = A0 + Hh / Q, Ap + Hh / Q, Am + Hh / Q
            check(Ab0 >= 0 and Abp >= 0 and Abm >= 0, "Abar >= 0")
            psi = mult(S, Q, lambda p: Fr(p, p - 1))
            if pure[0]:
                npure[0] += 1; check(Ec == A0 and Nc == Ab0, "pure (e1,1,1): E = A_0")
                rest = B
            elif pure[1]:
                npure[1] += 1; check(Ec == Ap and Nc == Abp, "pure (e1d,e2,1): E = A_+")
                rest = B
            elif pure[2]:
                npure[2] += 1; check(Ec == Am and Nc == Abm, "pure (e1d,1,e3): E = A_-")
                rest = B
            else:
                rest = B - Nc; S2_mixedN += aal * Nc
                # every h == c (Q) with |h| < H avoids Delta
                check(c % Q not in (0, d % Q, (-d) % Q), "mixed triple: c not in Delta mod Q")
            if r0 > 1: check(Ab0 <= (Hh / Q) * Fr(r0, S.phi(r0)), "Abar_0 <= (H/Q) r/phi(r)")
            if r0 > 1 and e1 >= Hh: check(Ab0 == 0 and A0 == -Hh / Q, "A_0 = -H/Q for e1 >= H, r > 1")
            if rp > 1: check(Abp <= (2 + d) * (Hh / Q) * Fr(rp, S.phi(rp)), "Abar_+ bound")
            if rm > 1: check(Abm <= (2 + d) * (Hh / Q) * Fr(rm, S.phi(rm)), "Abar_- bound")
            if rp > 1 and e1d * e2 >= Hh + d: check(Abp == 0, "Abar_+ = 0 for n_+ >= H + delta")
            if rm > 1 and e1d * e3 >= Hh + d: check(Abm == 0, "Abar_- = 0 for n_- >= H + delta")
            # Lemma rs:lem:avg(ii): c(t) is one of the classes over which A_bullet averages
            check(c % e1 == 0 and math.gcd(c, r0) == 1, "c among the classes of A_0")
            check((c - d) % (e1d * e2) == 0 and math.gcd(c - d, rp) == 1, "c among the classes of A_+")
            check((c + d) % (e1d * e3) == 0 and math.gcd(c + d, rm) == 1, "c among the classes of A_-")
            check(abs(rest) <= (7 + 2 * d) * (Hh / Q) * psi, "|B - [mixed] N| <= (7+2 delta)(H/Q) psi(Q)")
            S2_nonN_abs += aal * abs(rest)
        else:                                                     # ---- middle range: (C3)
            nmid += 1
            inI0, inIp, inIm = r0 <= Z0, rp <= Z0, rm <= Z0
            if inI0 + inIp + inIm > 1: overlaps += 1
            tauphi = lambda m: Fr(len(S.divs(m)), S.phi(m))
            check(abs(A0) <= tauphi(r0) and abs(Ap) <= tauphi(rp) and abs(Am) <= tauphi(rm), "|A| <= tau/phi")
            # regions (when they overlap, assign by priority I0, I+, I- : only used if hyp_disj fails)
            if inI0:
                reg["I0"] += al * (Ec - A0); disc["I0"] += al * (-Ap - Am); discabs["I0"] += aal * (abs(Ap) + abs(Am))
            elif inIp:
                reg["I+"] += al * (Ec - Ap); disc["I+"] += al * (-A0 - Am); discabs["I+"] += aal * (abs(A0) + abs(Am))
            elif inIm:
                reg["I-"] += al * (Ec - Am); disc["I-"] += al * (-A0 - Ap); discabs["I-"] += aal * (abs(A0) + abs(Ap))
            else:
                reg["W"] += al * Ec; disc["W"] += al * (-A0 - Ap - Am)
                discabs["W"] += aal * (abs(A0) + abs(Ap) + abs(Am))
                WA0 += aal * abs(A0); WApm += aal * (abs(Ap) + abs(Am))
    if hyp_disj: check(overlaps == 0, "regions must be disjoint when delta Z0^2 Lm <= H")

    # ---- explicit bounds --------------------------------------------------------------------------------
    P = math.prod(PR); Ed = sorted(f for f, mu in S.divs(P))
    Wf = {e: mult(S, e, Wp) for e in Ed}
    psi = {e: mult(S, e, lambda p: Fr(p, p - 1)) for e in Ed}
    # (C1):  S1 <= (1/H) sum_{1 < Q <= H/Lm} W(Q)
    B1 = sum(Wf[e] for e in Ed if e > 1 and e * Lm <= Hh) / Hh
    check(S1 <= B1, "(C1) explicit bound: %s > %s" % (float(S1), float(B1)))
    # (C2):  |S2| <= (7+2 delta) H sum_{Q > H Lp} W(Q) psi(Q)/Q^2 + (H Lp)^{-1} sum_h G1(h) G2(h-delta) G2(h+delta)
    B2a = (7 + 2 * d) * Hh * sum(Wf[e] * psi[e] / (e * e) for e in Ed if e > Hh * Lp)
    G1 = lambda h: math.prod(1 + Up(p) for p in odd_prime_divisors(h))
    G2 = lambda h: math.prod(1 + Vp(p) for p in odd_prime_divisors(h))
    hol = [(G1(h), G2(h - d), G2(h + d)) for h in S.hs if h not in (0, d, -d)]
    B2b = sum(x * y_ * z for x, y_, z in hol) / (Hh * Lp)
    check(S2_nonN_abs <= B2a, "(C2) non-N part: %s > %s" % (float(S2_nonN_abs), float(B2a)))
    check(S2_mixedN <= B2b, "(C2) mixed N part: %s > %s" % (float(S2_mixedN), float(B2b)))
    check(abs(S2signed) <= S2_nonN_abs + S2_mixedN, "(C2) triangle inequality")
    # Hoelder (exponents 2, 4, 4), in floating point
    hsum = float(sum(x * y_ * z for x, y_, z in hol))
    hbound = (sum(float(x) ** 2 for x, _, _ in hol)) ** 0.5 * (sum(float(v) ** 4 for _, v, _ in hol)) ** 0.25 \
             * (sum(float(v) ** 4 for _, _, v in hol)) ** 0.25
    check(hsum <= hbound * (1 + 1e-12), "Hoelder")
    # (C3), regions I_0, I_+, I_-:  each <= (2 delta Lm Z0 / H) sum_{Q <= H Lp} (W(Q)/Q) prod_{p|Q} 2p/(p-1)
    F8 = {e: Wf[e] * mult(S, e, lambda p: Fr(2 * p, p - 1)) for e in Ed}
    B3 = (2 * d * Lm * Z0 / Hh) * sum(F8[e] / e for e in Ed if e <= Hh * Lp)
    for k in ("I0", "I+", "I-"):
        check(discabs[k] <= B3, "(C3) bound on %s: %s > %s" % (k, float(discabs[k]), float(B3)))
    # (C3), region W
    F4 = {e: mult(S, e, lambda p: 4 * Vp(p) * Fr(p, p - 1)) for e in Ed}
    F6 = {e: mult(S, e, lambda p: (Up(p) + Vp(p)) * Fr(2 * p, p - 1)) for e in Ed}
    cdel = math.prod(1 + Fr(1, p - 2) for p in PR if d % p == 0)
    BW0 = sum(mult(S, e, Up) / e for e in Ed if e <= Hh * Lp) * sum(F4[e] / (e * e) for e in Ed if e > Z0)
    BWpm = 2 * cdel * sum(mult(S, e, Vp) / e for e in Ed if e <= Hh * Lp) * sum(F6[e] / (e * e) for e in Ed if e > Z0)
    check(WA0 <= BW0, "(C3) W, A_0 part: %s > %s" % (float(WA0), float(BW0)))
    check(WApm <= BWpm, "(C3) W, A_+- part: %s > %s" % (float(WApm), float(BWpm)))
    check(discabs["W"] == WA0 + WApm, "bookkeeping W")

    # ---- (iii) exact decomposition ----------------------------------------------------------------------
    E01 = S.E(0, 1)
    kept = reg["I0"] + reg["I+"] + reg["I-"] + reg["W"]
    discarded = disc["I0"] + disc["I+"] + disc["I-"] + disc["W"]
    check(lhs == 2 * (1 - C) * E01 + C * (S1signed + kept + discarded + S2signed), "decomposition identity")
    err = lhs - C * kept
    errbound = 2 * abs(1 - C) * E01 + abs(C) * (S1 + sum(discabs.values()) + S2_nonN_abs + S2_mixedN)
    check(abs(err) <= errbound, "final proposition: |Err| <= explicit bound")
    check(abs(err) <= 2 * abs(1 - C) / (4 * Hh) + abs(C) * (B1 + B2a + B2b + 3 * B3 + BW0 + BWpm),
          "final proposition: |Err| <= explicit bound (arithmetic sums)")
    check(abs(C) <= 3, "|C| <= 3")
    print("  delta=%-2d y=%-2d H=%-7s Lm=%-4s Lp=%-4s Z0=%-4s | #T=%d mid=%d large=%d pure=%s disjoint=%s"
          % (d, y, Hh, Lm, Lp, Z0, len(T), nmid, nlarge, npure, "yes" if overlaps == 0 else "NO(%d)" % overlaps))
    print("     R=%+.6e  C=%+.5f | S1=%.3e<=%.3e | S2: |signed|=%.3e nonN=%.3e<=%.3e mixedN=%.3e<=%.3e"
          % (float(lhs), float(C), float(S1), float(B1), abs(float(S2signed)), float(S2_nonN_abs), float(B2a),
             float(S2_mixedN), float(B2b)))
    print("     C3: I0=%.3e I+=%.3e I-=%.3e <=%.3e | W: A0 %.3e<=%.3e, A+- %.3e<=%.3e | Err=%+.3e  [%.1fs]"
          % (float(discabs["I0"]), float(discabs["I+"]), float(discabs["I-"]), float(B3), float(WA0), float(BW0),
             float(WApm), float(BWpm), float(err), time.time() - t0))

def test_major_hypothesis():
    """Hypothesis of Lemma ez:lem:major for the functions used in easy.tex: sup_p p (F_p/k - 1) is finite
    (attained at a small prime), and the elementary inequalities (ez:lambda)."""
    primes = odd_primes_upto(20000)
    lam = lambda p: Fr(p, abs(p - 4)); pi_ = lambda p: Fr(p, p - 1)
    fam = {"W_k (k lambda_p)": (lambda p: lam(p), 1), "F_k (k lambda_p pi_p)": (lambda p: lam(p) * pi_(p), 1),
           "G_1^2 ((1+2 lambda_p)^2)": (lambda p: (1 + 2 * lam(p)) ** 2, 9),
           "G_2^4 ((1+lambda_p)^4)": (lambda p: (1 + lam(p)) ** 4, 16)}
    out = []
    for name, (f, k) in fam.items():
        vals = [(p * (f(p) / k - 1), p) for p in primes]
        K, pK = max(vals)
        check(K < 1100 and vals[-1][0] < K, "K finite for " + name)
        out.append("%s: K=%.1f at p=%d" % (name, float(K), pK))
    for p in primes:
        check(1 <= lam(p) <= 5 and lam(p) <= 1 + Fr(20, p) and pi_(p) <= 1 + Fr(2, p), "(ez:lambda)")
        check(lam(p) * pi_(p) <= 1 + Fr(36, p) and 1 + 2 * lam(p) <= 3 * (1 + Fr(14, p))
              and 1 + lam(p) <= 2 * (1 + Fr(10, p)) and Fr(p + 1, p - 1) <= p, "applications paragraph")
    print("(ii)  hypothesis of Lemma 'major' (k, K):  " + ";  ".join(out))

def test_absolute_divergence():
    """Illustration (not a proof): the pure tail sum_{e1 > H Lp} |a(e1)| |E(0;e1)| is NOT small, while the
    bracket E - A_0 vanishes identically there; so (C2) cannot be proved with absolute values."""
    for y in (23, 29, 31):
        S = Setting(1, y, 50)
        tot = Fr(0)
        for e1, e2, e3, al in S.triples():
            if e2 == 1 and e3 == 1 and e1 > 50 * 5: tot += abs(al) * abs(S.E(0, e1))
        print("     y=%d: sum_{e1 > 5H} |a(e1)| |E(0;e1)| = %.4f   (grows with y; cancels exactly against A_0)" % (y, float(tot)))

if __name__ == "__main__":
    T0 = time.time()
    test_E_facts()
    print("(ii)  setup.tex: expansions, mean one, m_0, m_1, identity (**), exact arithmetic")
    for delta, y, H in [(1, 13, Fr(75, 2)), (2, 13, 20), (3, 13, 50), (5, 17, Fr(247, 2)), (15, 13, 100), (6, 17, Fr(1001, 10)),
                        (1, 17, 3), (7, 13, Fr(3, 2)), (1, 13, 1)]:
        r = test_setup(delta, y, H)
        print("  delta=%-2d y=%-2d H=%-6s  sum w rho = %+.12f   all identities exact" % (delta, y, H, r))
    test_major_hypothesis()
    print("(ii)+(iii)  easy.tex: explicit inequalities for (C1)-(C3) and the exact decomposition")
    cases = [
        (1, 23, Fr(75, 2), 3, 2, 2, True),
        (1, 19, 400, 4, 6, 5, True),
        (1, 19, Fr(2467, 5), 2, Fr(7, 2), 12, True),
        (3, 23, 300, 3, 4, 5, True),
        (5, 23, Fr(1235, 2), 5, 10, 4, True),
        (2, 19, 250, Fr(5, 2), 2, 7, True),
        (15, 19, 1000, 2, 8, 5, True),
        (6, 23, Fr(7001, 7), 4, 3, 6, True),
        (1, 19, 3000, 10, 20, 15, False),
        (1, 29, 800, 5, 7, 8, False),
        (3, 29, Fr(4001, 3), 6, 30, 9, False),
        (1, 19, 60, 2, 2, 9, True),          # delta Z0^2 Lm > H: regions may overlap (reported, not an error)
        (1, 19, 5, 1, 1, 1, True),           # degenerate parameters
        (3, 19, 3, 1, 1, 1, True),           # H = max(3, delta)
    ]
    for c in cases: test_easy(*c)
    print("(illustration) why (C2) is not an absolute bound:")
    test_absolute_divergence()
    print("ALL %d CHECKS PASSED  [%.1fs]" % (CHECKS, time.time() - T0))
