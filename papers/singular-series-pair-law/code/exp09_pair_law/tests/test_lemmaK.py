#!/usr/bin/env python3
"""
Numerical tests for tex/lemmaK.tex  (Lemmas C, W, K0, D, K and the corollary).

Usage:   python3 test_lemmaK.py [test names ...]        (default: all)
Tests:   local  k0small  k0rand  diff  skappa  ksmall  krand1  krand2  krand3  cor

Every test prints the worst ratio  (left side)/(right side)  of the inequality
it checks.  A ratio > 1 (beyond rounding, 1e-9) would disprove the statement.

Exact sums are computed in C (ksum.c -> libksum.so; built automatically).
"""
import bisect
import ctypes
import math
import os
import random
import subprocess
import sys
import time
from itertools import product

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LIB = os.path.join(HERE, "libksum.so")
SRC = os.path.join(HERE, "ksum.c")
if (not os.path.exists(LIB)) or os.path.getmtime(LIB) < os.path.getmtime(SRC):
    subprocess.check_call(["gcc", "-O2", "-shared", "-fPIC", "-o", LIB, SRC, "-lm"])
lib = ctypes.CDLL(LIB)
i64 = ctypes.c_int64
dp = ctypes.POINTER(ctypes.c_double)
lib.ksum_prefix.argtypes = [i64, i64, i64, i64, i64, i64, dp, dp]
lib.ksum.argtypes = [i64, i64, i64, i64, i64, i64, dp, dp]
lib.gsum.argtypes = [i64, i64, i64, i64, ctypes.c_int,
                     ctypes.POINTER(i64), ctypes.POINTER(ctypes.c_int32), dp, dp]

TOL = 1e-9


# ----------------------------------------------------------------- arithmetic
def sieve(n):
    s = bytearray([1]) * (n + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(n + 1) if s[i]]


PRIMES = sieve(1100000)
ODD_PRIMES = PRIMES[1:]


def factor(n):
    f = []
    for p in PRIMES:
        if p * p > n:
            break
        while n % p == 0:
            f.append(p)
            n //= p
    if n > 1:
        f.append(n)
    return f


def omega(n):
    return len(set(factor(n)))


def is_odd_squarefree(n):
    f = factor(n)
    return n % 2 == 1 and len(f) == len(set(f))


def ramanujan(q, a):
    """c_q(a) for squarefree q."""
    c = 1
    for p in factor(q):
        c *= (p - 1) if a % p == 0 else -1
    return c


def ell(q):
    """ell(q) = sum_{1 <= b <= (q-1)/2} 1/b  (q odd)."""
    return sum(1.0 / b for b in range(1, (q - 1) // 2 + 1))


# ----------------------------------------------------------- exact sums (C)
def prefix(q, a, lo, M, r=1, s=0):
    """complex prefix sums P[0..M] of F(n), n = lo .. lo+M-1."""
    re = np.zeros(M + 1)
    im = np.zeros(M + 1)
    lib.ksum_prefix(q, a, lo, M, r, s, re.ctypes.data_as(dp), im.ctypes.data_as(dp))
    return re + 1j * im


def gsum(Q, a, lo, M, shifts, eps):
    D = len(shifts)
    t = (i64 * D)(*shifts)
    e = (ctypes.c_int32 * D)(*eps)
    re = ctypes.c_double()
    im = ctypes.c_double()
    lib.gsum(Q, a, lo, max(M, 0), D, t, e, ctypes.byref(re), ctypes.byref(im))
    return complex(re.value, im.value)


# -------------------------------------------------- right-hand sides (as proved)
def E_K0(q, a):
    """Lemma K0:  2^omega(q) (a,q)^{1/2} q^{1/2} (1 + ln q)."""
    return 2.0 ** omega(q) * math.sqrt(math.gcd(a, q) * q) * (1 + math.log(q))


def E_K0_sharp(q, a):
    """Lemma K0 (second bound):  2^omega(q) (q/(a,q))^{1/2} (1 + ln q)."""
    return 2.0 ** omega(q) * math.sqrt(q / math.gcd(a, q)) * (1 + math.log(q))


def c_l(l):
    return 2.0 ** (1.5 * l + 1)


def rhs_K(qs, a, N):
    """Lemma K, inequality (K*):  qs = [q_0, q_1, ..., q_l].  Returns
    (sharp bound (K*), blueprint-shaped bound (K), diagonal part)."""
    l = len(qs) - 1
    q0 = qs[0]
    diag = 0.0
    for j in range(1, l + 1):
        K = math.floor(N / qs[l - j + 1])
        assert K >= 1
        diag += 2.0 * N * K ** (-(2.0 ** (-j)))
    g = math.gcd(a, q0)
    w0 = omega(q0)
    sharp_in = 0.5 * c_l(l) ** w0 * math.sqrt(g) * (q0 ** -0.5 + math.sqrt(q0) * (1 + math.log(q0)) / N)
    Lam = c_l(l) ** w0 * math.sqrt(g) * (1 + math.log(q0))
    blue_in = Lam * (math.sqrt(q0) / N + q0 ** -0.5)
    e = 2.0 ** (-l)
    return diag + 2.0 * N * sharp_in ** e, diag + 2.0 * N * blue_in ** e, diag


class Worst:
    def __init__(self, name):
        self.name = name
        self.r = -1.0
        self.info = None
        self.n = 0

    def add(self, lhs, rhs, info=None):
        self.n += 1
        r = lhs / rhs if rhs > 0 else (0.0 if lhs <= TOL else float("inf"))
        if r > self.r:
            self.r = r
            self.info = info

    def report(self):
        flag = "OK" if self.r <= 1 + TOL else "*** VIOLATION ***"
        print(f"  {self.name:<58s} worst ratio {self.r:.6f}  [{self.n} cases] {flag}")
        if self.info is not None:
            print(f"      at {self.info}")
        return self.r <= 1 + TOL


# ------------------------------------------------------------------ test: local
def test_local(rng):
    """Lemma W (local complete sums) and the degeneracy criterion.
    (1) for random families (t_i, eps_i), all alpha, beta mod p:
        |W_p| <= the cited Weil bound (v poles) + (u - v) <= 2 D sqrt(p)
        whenever beta != 0 or (alpha != 0 and R != 0 in F_p(X));
    (2) for the 2^l shifts t_T = sum_{i in T} h_i, signs (-1)^{|T|}:
        R = 0 in F_p(X)  <=>  p | h_1...h_l  or  p <= l."""
    w_cited = Worst("Lemma W0 (cited Weil bound, exact form) + (u-v)")
    w_2D = Worst("Lemma W:  |W_p| <= 2 D sqrt(p)")
    w_triv = Worst("Lemma W:  |W_p| <= p (always)")
    ok_crit = True
    ncrit = 0
    primes = [p for p in ODD_PRIMES if p <= 61]
    for p in primes:
        inv = np.zeros(p, dtype=np.int64)
        for x in range(1, p):
            inv[x] = pow(x, p - 2, p)
        ms = np.arange(p)
        for D in (1, 2, 3, 4, 8, 16):
            for trial in range(6):
                if trial < 3 and D in (2, 4, 8, 16):
                    l = int(math.log2(D))
                    hs = [rng.randrange(-3 * p, 3 * p) for _ in range(l)]
                    if trial == 1:
                        hs[rng.randrange(l)] = p * rng.randrange(-2, 3)
                    shifts, eps = [], []
                    for T in product((0, 1), repeat=l):
                        shifts.append(sum(h for h, b in zip(hs, T) if b))
                        eps.append((-1) ** sum(T))
                else:
                    shifts = [rng.randrange(-2 * p, 2 * p) for _ in range(D)]
                    eps = [rng.choice((1, -1)) for _ in range(D)]
                c = [0] * p
                for t, e in zip(shifts, eps):
                    c[t % p] += e
                v = sum(1 for x in c if x % p != 0)          # number of finite poles
                u = len(set(t % p for t in shifts))           # excluded points
                good = np.ones(p, dtype=bool)
                R = np.zeros(p, dtype=np.int64)
                for t, e in zip(shifts, eps):
                    y = (ms + t) % p
                    good &= (y != 0)
                    R += e * inv[y]
                R %= p
                # all (alpha, beta) at once
                al = np.arange(p).reshape(p, 1, 1)
                be = np.arange(p).reshape(1, p, 1)
                ph = (al * R.reshape(1, 1, p) + be * ms.reshape(1, 1, p)) % p
                W = (np.exp(2j * np.pi * ph / p) * good.reshape(1, 1, p)).sum(axis=2)
                A = np.abs(W)
                w_triv.add(A.max(), p, (p, D))
                # beta != 0:  P/Q with deg P = v+1 > deg Q = v:  (v+1 + (v+1) - 2) sqrt p
                b1 = 2 * v * math.sqrt(p) + (u - v)
                w_cited.add(A[:, 1:].max(), b1, (p, D, shifts, eps, "beta!=0")) if b1 > 0 else None
                if b1 == 0:
                    assert A[:, 1:].max() < 1e-9
                w_2D.add(A[:, 1:].max(), 2 * D * math.sqrt(p), (p, D, "beta!=0"))
                if v > 0:
                    # beta = 0, alpha != 0, R != 0: deg P <= v-1 < deg Q = v: (v + v - 2) sqrt p + 1
                    b0 = (2 * v - 2) * math.sqrt(p) + 1 + (u - v)
                    w_cited.add(A[1:, 0].max(), b0, (p, D, shifts, eps, "beta=0"))
                    w_2D.add(A[1:, 0].max(), 2 * D * math.sqrt(p), (p, D, "beta=0"))
    # degeneracy criterion
    for p in [3, 5, 7, 11, 13, 17, 19, 23]:
        for l in (1, 2, 3, 4, 5, 6):
            for trial in range(300):
                hs = [rng.randrange(-4 * p, 4 * p) for _ in range(l)]
                c = [0] * p
                for T in product((0, 1), repeat=l):
                    c[sum(h for h, b in zip(hs, T) if b) % p] += (-1) ** sum(T)
                zero = all(x % p == 0 for x in c)
                pred = (any(h % p == 0 for h in hs)) or (p <= l)
                ncrit += 1
                if zero != pred:
                    ok_crit = False
                    print("   CRITERION FAILS", p, l, hs)
    ok = w_cited.report() & w_2D.report() & w_triv.report()
    print(f"  degeneracy criterion  R_p = 0 <=> (p | prod h_i or p <= l):  "
          f"{'OK' if ok_crit else '*** FAILS ***'}  [{ncrit} cases]")
    return ok and ok_crit


# ---------------------------------------------------------------- test: k0small
def a_selection(q, rng, full_below=40, extra=3):
    if q <= full_below:
        return list(range(q))
    sel = {0, 1, 2, q - 1}
    fs = factor(q)
    for p in fs:
        sel.add(p % q)
        sel.add((q // p) % q)
        sel.add((2 * p) % q)
    for _ in range(extra):
        sel.add(rng.randrange(q))
    return sorted(sel)


def test_k0small(rng):
    """Lemma K0 for all odd squarefree q <= 451, selected a (all a if q <= 40),
    ALL intervals: for a window of w consecutive integers the real length N
    ranges over [w-1, w+1], so sup |S - (N/q) c_q(a)| is attained at N = w -+ 1.
    Also the congruence variant for a few r."""
    w1 = Worst("K0:  |S-(N/q)c_q(a)| <= 2^w (a,q)^.5 q^.5 (1+ln q)")
    w2 = Worst("K0': |S-(N/q)c_q(a)| <= 2^w (q/(a,q))^.5 (1+ln q)")
    w3 = Worst("K0 with n == s (mod r): same error bound")
    w4 = Worst("K0' with n == s (mod r)")
    w1b = Worst("K0  restricted to q >= 3")
    w2b = Worst("K0' restricted to q >= 3")
    for q in range(1, 452, 2):
        if not is_odd_squarefree(q):
            continue
        for a in a_selection(q, rng):
            c = ramanujan(q, a)
            P = prefix(q, a, 0, 2 * q + 2)
            E, Es = E_K0(q, a), E_K0_sharp(q, a)
            worst = 0.0
            for w in range(0, q + 2):
                S = P[w:w + q] - P[0:q]
                e = max(np.abs(S - (w - 1) * c / q).max(), np.abs(S - (w + 1) * c / q).max())
                if w == 0:
                    e = abs(c) / q          # empty window, N in [0, 1]
                worst = max(worst, e)
            w1.add(worst, E, (q, a))
            w2.add(worst, Es, (q, a))
            if q >= 3:
                w1b.add(worst, E, (q, a))
                w2b.add(worst, Es, (q, a))
        # congruence variant: n = s + r m, m in a window of w integers, N/r in [w-1, w+1]
        for _ in range(2):
            a = rng.choice(a_selection(q, rng))
            r = rng.choice([2, 3, 4, 5, 7, 8, 11, 16, 101, 1000, 12345])
            if math.gcd(r, q) != 1:
                continue
            s = rng.randrange(r)
            c = ramanujan(q, a)
            # values at n = s + r m, m = 0..2q+1
            vals = np.zeros(2 * q + 3, dtype=complex)
            for m in range(2 * q + 2):
                n = s + r * m
                if math.gcd(n, q) == 1:
                    vals[m + 1] = np.exp(2j * np.pi * ((a * pow(n, -1, q)) % q) / q) if q > 1 else 1.0
            P = np.cumsum(vals)
            worst = abs(c) / q
            for w in range(1, q + 2):
                S = P[w:w + q] - P[0:q]
                e = max(np.abs(S - (w - 1) * c / q).max(), np.abs(S - (w + 1) * c / q).max())
                worst = max(worst, e)
            w3.add(worst, E_K0(q, a), (q, a, r, s))
            w4.add(worst, E_K0_sharp(q, a), (q, a, r, s))
    return w1.report() & w2.report() & w1b.report() & w2b.report() & w3.report() & w4.report()


# ----------------------------------------------------------------- random moduli
def random_q(rng, nprimes, qmax=10 ** 6, small_first=False):
    """random odd squarefree q <= qmax with exactly nprimes prime factors
    (returned as the list of its prime factors, in random order)."""
    assert qmax >= math.prod(ODD_PRIMES[:nprimes])
    while True:
        ps = []
        rem = float(qmax)
        ok = True
        for i in range(nprimes):
            left = nprimes - i
            # leave room for the remaining (left-1) primes, each >= 3
            hi = rem / (3.0 ** (left - 1))
            if i < nprimes - 1:
                if small_first:
                    hi = min(hi, rng.choice([30, 100, 300, 1000]))
                else:
                    hi = min(hi, max(3.0, rem ** (1.0 / left)) * rng.choice([1, 1, 3]))
            if hi < 3:
                ok = False
                break
            x = math.exp(rng.uniform(math.log(3), math.log(hi)))
            if i == nprimes - 1 and rng.random() < 0.6:   # often make q close to qmax
                x = max(3.0, hi * rng.uniform(0.25, 1.0))
            k = bisect.bisect_right(ODD_PRIMES, x) - 1
            while k >= 0 and ODD_PRIMES[k] in ps:       # largest unused prime <= x
                k -= 1
            if k < 0:                                   # else smallest unused prime <= hi
                k = 0
                while ODD_PRIMES[k] in ps:
                    k += 1
                if ODD_PRIMES[k] > hi:
                    ok = False
                    break
            p = ODD_PRIMES[k]
            ps.append(p)
            rem = rem / p
        if ok and len(set(ps)) == nprimes and math.prod(ps) <= qmax:
            rng.shuffle(ps)
            return ps


def random_a(rng, ps):
    q = math.prod(ps)
    t = rng.random()
    if t < 0.45:
        while True:
            a = rng.randrange(1, max(q, 2))
            if math.gcd(a, q) == 1:
                return a * rng.choice([1, -1])
    if t < 0.5:
        return 0
    if t < 0.55:
        return 1
    # share a random nonempty subset of prime factors with q
    sub = [p for p in ps if rng.random() < 0.5] or [rng.choice(ps)]
    d = math.prod(sub)
    return d * rng.randrange(1, max(q // d, 2))


def test_k0rand(rng, budget=75.0):
    """Lemma K0 for random q <= 10^6 (1..4 prime factors), random a, random real
    intervals with N in [1, 2q]; also the congruence variant."""
    w1 = Worst("K0  (random q <= 1e6)")
    w2 = Worst("K0' (random q <= 1e6)")
    w3 = Worst("K0  with n == s (mod r)")
    w4 = Worst("K0' with n == s (mod r)")
    w5 = Worst("K0  (q >= 1e4 only, with or without congruence)")
    w6 = Worst("K0' (q >= 1e4 only, with or without congruence)")
    t0 = time.time()
    it = 0
    while time.time() - t0 < budget:
        it += 1
        npr = rng.choice([1, 2, 2, 3, 3, 4, 4])
        ps = random_q(rng, npr, qmax=rng.choice([10 ** 4, 10 ** 5, 10 ** 6, 10 ** 6]))
        q = math.prod(ps)
        a = random_a(rng, ps)
        c = ramanujan(q, a)
        E, Es = E_K0(q, a), E_K0_sharp(q, a)
        L = 3 * q + 5
        variant = (it % 3 == 0)
        if variant:
            while True:
                r = rng.choice([2, 4, 5, 7, 16, 64, 1001, rng.randrange(2, 5000)])
                if math.gcd(r, q) == 1:
                    break
            s = rng.randrange(r)
            L = min(r * (2 * q + 5), 4 * 10 ** 6)
            P = prefix(q, a, 0, L, r, s)
        else:
            r, s = 1, 0
            P = prefix(q, a, 0, L)
        nint = 4000
        Nmax = min(2 * q * r, L - 3)
        Ns = np.exp(np.array([rng.uniform(0, math.log(Nmax)) for _ in range(nint)]))
        xs = np.array([rng.uniform(0, L - 2 - n) for n in Ns])
        ys = xs + Ns
        lo = np.ceil(xs).astype(np.int64)          # closed interval [x, y]
        hi = np.floor(ys).astype(np.int64)
        S = P[hi + 1] - P[lo]
        err = np.abs(S - Ns / (r * q) * c)
        k = int(np.argmax(err))
        info = (q, ps, a, r, s, float(xs[k]), float(Ns[k]))
        if q >= 10 ** 4:
            w5.add(err[k], E, info)
            w6.add(err[k], Es, info)
        if variant:
            w3.add(err[k], E, info)
            w4.add(err[k], Es, info)
        else:
            w1.add(err[k], E, info)
            w2.add(err[k], Es, info)
    return w1.report() & w2.report() & w3.report() & w4.report() & w5.report() & w6.report()


# ------------------------------------------------------------------- test: diff
def test_diff(rng, budget=60.0):
    """Lemma D (one differencing step), with all T_kappa computed exactly:
       |T|^2 <= 4N^2/K + (2N/K) sum_{0<|k|<K} (1-|k|/K) |T_k|,
       T over a set J of M <= N+1 consecutive integers, 1 <= K <= N/q."""
    w = Worst("Lemma D: |T|^2 <= 4N^2/K + (2N/K) sum (1-|k|/K)|T_k|")
    wneed = Worst("  (same with blueprint's 2N^2/K + unweighted sum: FYI)")
    wgen = Worst("Lemma D restricted to Q' >= 3 and q >= 3")
    t0 = time.time()
    # degenerate extreme cases first (q = Q' = 1)
    cases = [(1, 1, 0, [0], [1], 0, 2, 1.0, 1), (1, 1, 0, [0], [1], 0, 3, 2.0, 2),
             (1, 3, 0, [0], [1], 0, 4, 3.0, 1), (1, 3, 1, [0], [1], 1, 7, 6.0, 2)]
    while time.time() - t0 < budget:
        if cases:
            Qp, q, a, shifts, eps, lo, M, N, K = cases.pop()
        else:
            # Q = Q' * q, coprime odd squarefree
            while True:
                qf = random_q(rng, rng.choice([1, 1, 2]), qmax=rng.choice([15, 60, 300]))
                Qf = random_q(rng, rng.choice([1, 1, 2]), qmax=rng.choice([30, 300, 3000, 30000]))
                if not set(qf) & set(Qf):
                    break
            q = math.prod(qf) if rng.random() > 0.1 else 1
            Qp = math.prod(Qf) if rng.random() > 0.1 else 1
            a = random_a(rng, Qf + qf)
            D = rng.choice([1, 1, 2, 4])
            if D == 1:
                shifts, eps = [0], [1]
            else:
                shifts = [rng.randrange(-50, 50) for _ in range(D)]
                eps = [rng.choice([1, -1]) for _ in range(D)]
            Kmax = rng.choice([1, 2, 3, 5, 10, 30, 80])
            N = q * rng.uniform(1, Kmax + 1)
            N = float(math.floor(N)) if rng.random() < 0.5 else N
            K = rng.randint(1, math.floor(N / q)) if rng.random() < 0.3 else math.floor(N / q)
            M = math.floor(N) + 1 if rng.random() < 0.7 else rng.randint(1, math.floor(N) + 1)
            lo = rng.randrange(0, Qp * q)
        Q = Qp * q
        T = gsum(Q, a, lo, M, shifts, eps)
        qbar = pow(q, -1, Qp) if Qp > 1 else 0
        tot_w = 0.0
        tot_u = 0.0
        for k in range(1, K):
            for kap in (k, -k):
                sh = shifts + [t + kap * q for t in shifts]
                ep = eps + [-e for e in eps]
                # m in J and m + kap q in J
                l2 = max(lo, lo - kap * q)
                h2 = min(lo + M - 1, lo + M - 1 - kap * q)
                Tk = gsum(Qp, a * qbar, l2, h2 - l2 + 1, sh, ep)
                tot_w += (1 - k / K) * abs(Tk)
                tot_u += abs(Tk)
        w.add(abs(T) ** 2, 4 * N * N / K + 2 * N / K * tot_w, (Qp, q, a, shifts, eps, lo, M, N, K))
        wneed.add(abs(T) ** 2, 2 * N * N / K + 2 * N / K * tot_u, (Qp, q, a, shifts, eps, lo, M, N, K))
        if Qp >= 3 and q >= 3:
            wgen.add(abs(T) ** 2, 4 * N * N / K + 2 * N / K * tot_w, (Qp, q, a, shifts, eps, lo, M, N, K))
    ok = w.report() & wgen.report()
    wneed.n and print(f"  FYI blueprint form 2N^2/K + (2N/K) sum |T_k| (not claimed): worst ratio "
                      f"{wneed.r:.4f} at {wneed.info}")
    return ok


# ----------------------------------------------------------------- test: skappa
def test_skappa(rng, budget=45.0):
    """The bound for the fully differenced sums used in the proof of Lemma K:
       |S_kappa| <= 2^{(l+1) omega(q0)} q0^{1/2} (a kappa_1..kappa_l, q0)^{1/2}
                    * ( M/q0 + ell(q0) ),      M = number of integers summed over
       (shifts t_T = sum_{i in T} kappa_i q_i, signs (-1)^{|T|}, modulus q0)."""
    w = Worst("|S_kappa| <= 2^{(l+1)w} (q0 g)^.5 (M/q0 + ell(q0))")
    t0 = time.time()
    while time.time() - t0 < budget:
        l = rng.choice([1, 2, 3])
        ps0 = random_q(rng, rng.choice([1, 1, 2, 2, 3]), qmax=rng.choice([105, 500, 5000, 50000]))
        q0 = math.prod(ps0)
        qi = []
        for _ in range(l):
            while True:
                x = rng.choice([1, 3, 5, 7, 11, 13, 15, 21, 35, 101, 1001])
                if math.gcd(x, q0) == 1:
                    qi.append(x)
                    break
        a = random_a(rng, ps0)
        # kappas: sometimes multiples of primes of q0 (degenerate cases)
        kap = []
        for i in range(l):
            k = rng.randrange(1, 200) * rng.choice([1, -1])
            if rng.random() < 0.3:
                k *= rng.choice(ps0)
            kap.append(k)
        shifts, eps = [], []
        for T in product((0, 1), repeat=l):
            shifts.append(sum(k * qq for k, qq, b in zip(kap, qi, T) if b))
            eps.append((-1) ** sum(T))
        M = int(math.exp(rng.uniform(0, math.log(4 * q0 + 10))))
        M = min(M, 200000 // len(shifts))
        lo = rng.randrange(q0)
        S = gsum(q0, a, lo, M, shifts, eps)
        g = math.gcd(a * math.prod(kap), q0)
        bound = 2.0 ** ((l + 1) * len(ps0)) * math.sqrt(q0 * g) * (M / q0 + ell(q0))
        w.add(abs(S), bound, (q0, qi, a, kap, lo, M))
    return w.report()


# ---------------------------------------------------------------- groupings
def ordered_factorizations(ps, l):
    """all ways to write q = q_0 ... q_l (ordered, factors may be 1)."""
    out = []
    for assign in product(range(l + 1), repeat=len(ps)):
        qs = [1] * (l + 1)
        for p, s in zip(ps, assign):
            qs[s] *= p
        out.append(qs)
    return out


def test_ksmall(rng, budget=100.0):
    """Lemma K for ALL odd squarefree q <= 300 (then random q <= 3000 until the
    time budget), all ordered factorizations q = q_0...q_l, l = 1,2,3, selected a,
    several N, and ALL intervals of length <= N (max over all windows of at most
    floor(N)+1 consecutive integers)."""
    ws = {l: Worst(f"Lemma K (K*), l={l}, all intervals of length <= N") for l in (1, 2, 3)}
    wb = {l: Worst(f"Lemma K (K) blueprint shape, l={l}") for l in (1, 2, 3)}
    t0 = time.time()
    qlist = [q for q in range(1, 301, 2) if is_odd_squarefree(q)]
    extra = 0
    idx = 0
    while time.time() - t0 < budget:
        if idx < len(qlist):
            q = qlist[idx]
            idx += 1
        else:
            extra += 1
            q = math.prod(random_q(rng, rng.choice([2, 3, 4]), qmax=3000))
        ps = factor(q)
        for a in a_selection(q, rng, full_below=16, extra=1):
            Wmax = 2 * q + 2
            P = prefix(q, a, 0, Wmax + q + 1)
            G = np.zeros(Wmax + 1)
            for wlen in range(1, Wmax + 1):
                G[wlen] = np.abs(P[wlen:wlen + q] - P[0:q]).max()
            G = np.maximum.accumulate(G)
            for l in (1, 2, 3):
                for qs in ordered_factorizations(ps, l):
                    m = max(qs[1:])
                    Ns = {m, m + 0.5, 2 * m, 3 * m + 0.99, 5 * m, 10 * m, q, 2 * q, max(m, q / 2), max(m, math.sqrt(q))}
                    for N in Ns:
                        N = float(N)
                        if N < m or N < 1 or math.floor(N) + 1 > Wmax:
                            continue
                        lhs = G[math.floor(N) + 1]
                        sharp, blue, _ = rhs_K(qs, a, N)
                        ws[l].add(lhs, sharp, (qs, a, N))
                        wb[l].add(lhs, blue, (qs, a, N))
    print(f"  (all q <= {qlist[min(idx, len(qlist)) - 1]} done: {idx >= len(qlist)}; plus {extra} random q <= 3000)")
    ok = True
    for l in (1, 2, 3):
        ok &= ws[l].report()
        ok &= wb[l].report()
    return ok


def test_krand(rng, l, budget=80.0):
    """Lemma K for random q <= 10^6 with 2, 3, 4 prime factors grouped into
    q_0..q_l; random a (also sharing factors with q); N log-uniform in
    [max_{i>=1} q_i, q]; random position.  Left side: |S(I)| and a lower bound for
    max over subintervals I' of |S(I')| (16-direction width of the prefix path)."""
    wS = Worst(f"Lemma K (K*), l={l}: |S(I)|")
    wsub = Worst(f"Lemma K (K*), l={l}: max over subintervals")
    wB = Worst(f"Lemma K (K) blueprint shape, l={l}: max over subintervals")
    wD = Worst(f"   FYI: max_sub |S| / (diagonal terms only), l={l}")
    wG = Worst(f"Lemma K (K*), l={l}: generic cases only (q_0>=3, (a,q)=1)")
    dirs = np.exp(-1j * np.pi * np.arange(16) / 16)
    t0 = time.time()
    while time.time() - t0 < budget:
        npr = rng.choice([2, 3, 4])
        ps = random_q(rng, npr, qmax=rng.choice([10 ** 5, 10 ** 6, 10 ** 6]),
                      small_first=rng.random() < 0.7)
        q = math.prod(ps)
        # grouping into q_0..q_l
        while True:
            assign = [rng.randrange(l + 1) for _ in ps]
            if npr >= l + 1 and rng.random() < 0.85 and len(set(assign)) < l + 1:
                continue
            break
        qs = [1] * (l + 1)
        for p, s in zip(ps, assign):
            qs[s] *= p
        if rng.random() < 0.6:           # usually put the largest factor at q_0
            j = max(range(l + 1), key=lambda i: qs[i])
            qs[0], qs[j] = qs[j], qs[0]
        a = random_a(rng, ps)
        m = max(qs[1:])
        N = math.exp(rng.uniform(math.log(m), math.log(max(q, m + 1))))
        if rng.random() < 0.3:
            N = float(math.floor(N))
        x = rng.uniform(0, q)
        lo, hi = math.ceil(x), math.floor(x + N)      # closed interval [x, x+N]
        if hi < lo:
            continue
        P = prefix(q, a, lo, hi - lo + 1)
        S = abs(P[-1])
        width = 0.0
        for d in dirs:
            pr = (P * d).real
            width = max(width, pr.max() - pr.min())
        sharp, blue, diag = rhs_K(qs, a, N)
        info = (qs, a, x, N)
        wS.add(S, sharp, info)
        wsub.add(width, sharp, info)
        wB.add(width, blue, info)
        wD.add(width, diag, info)
        if qs[0] >= 3 and math.gcd(a, q) == 1:
            wG.add(max(S, width), sharp, info)
    ok = wS.report() & wsub.report() & wB.report() & wG.report()
    print(f"  FYI (not a claim): max_sub|S| / diagonal terms alone: worst {wD.r:.4f} at {wD.info}")
    return ok


# -------------------------------------------------------------------- test: cor
def test_cor(rng, budget=30.0):
    """Corollary: | sum g(n) F(n) | <= (sup|g| + Var(g)) max_{I' initial segment} |S(I')|
    (exact maximum over initial segments; Var computed on the integer points)."""
    w = Worst("Corollary (partial summation)")
    t0 = time.time()
    while time.time() - t0 < budget:
        ps = random_q(rng, rng.choice([1, 2, 3]), qmax=rng.choice([105, 10 ** 4, 10 ** 5]))
        q = math.prod(ps)
        a = random_a(rng, ps)
        M = int(math.exp(rng.uniform(0, math.log(2 * q))))
        lo = rng.randrange(q)
        P = prefix(q, a, lo, M)
        F = np.diff(P)
        n = np.arange(M)
        kind = rng.randrange(6)
        if kind == 0:
            g = 1.0 / (1.0 + n / max(M, 1))
        elif kind == 1:
            g = np.cos(2 * np.pi * n * rng.uniform(0, 3) / max(M, 1)) * rng.uniform(0.1, 5)
        elif kind == 2:
            g = np.cumsum(np.where(np.random.default_rng(rng.randrange(10 ** 9)).random(M) < 3.0 / max(M, 1), 1.0, 0.0)) - 1
        elif kind == 3:
            g = np.exp(2j * np.pi * n * rng.uniform(0, 1) / max(M, 1)) * (1 + n / max(M, 1))
        elif kind == 4:
            g = np.conj(P[1:]) / (1 + np.abs(P[1:]))          # adversarial: aligned with partial sums
        else:
            g = np.sign(np.sin(n * rng.uniform(0, 20) / max(M, 1)) + 1e-12) * (M - n) / max(M, 1)
        lhs = abs((g * F).sum())
        var = np.abs(np.diff(g)).sum()
        rhs = (np.abs(g).max() + var) * np.abs(P).max()
        w.add(lhs, rhs, (q, a, lo, M, kind))
    return w.report()


# ------------------------------------------------------------------------- main
TESTS = {
    "local": (test_local, ()),
    "k0small": (test_k0small, ()),
    "k0rand": (test_k0rand, ()),
    "diff": (test_diff, ()),
    "skappa": (test_skappa, ()),
    "ksmall": (test_ksmall, ()),
    "krand1": (test_krand, (1,)),
    "krand2": (test_krand, (2,)),
    "krand3": (test_krand, (3,)),
    "cor": (test_cor, ()),
}

if __name__ == "__main__":
    names = sys.argv[1:] or list(TESTS)
    allok = True
    for name in names:
        rng = random.Random(20261010 + sum(map(ord, name)))
        t0 = time.time()
        fn, args = TESTS[name]
        print(f"[{name}] {fn.__doc__}")
        ok = fn(rng, *args)
        allok &= bool(ok)
        print(f"[{name}] done in {time.time() - t0:.1f}s\n")
    print("ALL INEQUALITIES HOLD" if allok else "*** SOME INEQUALITY FAILED ***")
    sys.exit(0 if allok else 1)
