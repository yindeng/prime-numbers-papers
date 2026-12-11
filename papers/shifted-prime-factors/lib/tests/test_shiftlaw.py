"""shiftlaw (C, new in exp237): Omega/omega/largest prime factor of p+a over primes, any shift a, with the HL model.
a = 2 reproduces shiftomega exactly; other shifts against sympy."""
import os, subprocess, math
from collections import Counter, defaultdict
from sympy import factorint, isprime, primefactors

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'shiftlaw')
SO = os.path.join(HERE, '..', 'primelab', 'shiftomega')
C2 = 0.66016181584686957392781211
NB = 1000


def out(args):
    return subprocess.run(args, check=True, capture_output=True, text=True).stdout


def numbers(text):
    return [l for l in text.splitlines() if not l.startswith('#')]


def test_a2_equals_shiftomega():
    for bands, x0 in [('100000', None), ('1000000000300000', '1000000000000000')]:
        a = out([SO, 'data+lpf', bands] + ([x0] if x0 else []))
        b = out([BIN, 'data+lpf', '2', bands] + ([x0] if x0 else []))
        assert numbers(a) == numbers(b)


def brute(a, lo, hi):
    S = 2 * C2
    for l in primefactors(abs(a)):
        if l > 2: S *= (l - 1) / (l - 2)
    T = defaultdict(Counter); H = defaultdict(Counter)
    for n in range(max(3, lo + 1) | 1, hi + 1, 2):
        m = n + a
        if m < 2: continue
        f = factorint(m); k, kd = sum(f.values()), len(f)
        w = 0.0 if any(l > 2 and a % l == 0 for l in f) else S
        for l in f:
            if l > 2 and a % l: w *= (l - 1) / (l - 2)
        ln = math.log(n); w /= ln
        big = max(f); b = NB if big == m else min(NB - 1, int(math.log(big) / ln * NB))
        isp = isprime(n)
        T[k]['MO'] += w; T[kd]['Mw'] += w; T[k]['BO'] += 2 / ln; T[kd]['Bw'] += 2 / ln
        T[k]['PO'] += isp; T[kd]['Pw'] += isp
        H[b]['M'] += w; H[b]['B'] += 2 / ln; H[b]['P'] += isp
    return T, H


def parse(text):
    T, H = {}, {}
    for l in text.splitlines():
        if l.startswith('#'): continue
        s = l.split()
        if s[0] == 'L': H[int(s[2])] = [float(v) for v in s[3:]]
        else: T[int(s[1])] = [float(v) for v in s[2:]]
    return T, H


def test_against_sympy():
    for a, lo, hi in [(-1, 0, 30000), (6, 10 ** 12 - 7, 10 ** 12 + 20000), (30, 10 ** 9, 10 ** 9 + 30000),
                      (1, 10 ** 12, 10 ** 12 + 20000), (-210, 10 ** 6, 10 ** 6 + 30000)]:
        args = [BIN, 'data+lpf', str(a), str(hi)] + ([str(lo)] if lo else [])
        T, H = parse(out(args)); bT, bH = brute(a, lo, hi)
        for k in set(T) | set(bT):
            r = T.get(k, [0] * 6); e = bT[k]
            assert abs(r[0] - e['MO']) < 1e-5 and abs(r[1] - e['Mw']) < 1e-5
            assert abs(r[2] - e['BO']) < 1e-5 and abs(r[3] - e['Bw']) < 1e-5
            assert r[4] == e['PO'] and r[5] == e['Pw'], (a, k)
        for b in set(H) | set(bH):
            r = H.get(b, [0, 0, 0]); e = bH[b]
            assert abs(r[0] - e['M']) < 1e-5 and abs(r[1] - e['B']) < 1e-5 and r[2] == e['P'], (a, b)


def test_model_total_near_prime_count():
    """the HL weights average to 1: model total ~ base total over a long window (singular series correct)."""
    for a in (-1, 6, 30):
        T, _ = parse(out([BIN, 'model', str(a), str(10 ** 9 + 10 ** 7), str(10 ** 9)]))
        M = sum(r[0] for r in T.values()); B = sum(r[2] for r in T.values())
        assert abs(M / B - 1) < 2e-3, (a, M / B)


def test_shift_primes_beyond_sieve_bound():
    """review: prime factors of a that exceed the sieve bound (or survive as the leftover cofactor)
    must enter the singular series and exclude m; tiny windows where this happens, against brute force."""
    for a, lo, hi in [(-210, 210, 230), (101, 0, 100), (-1001, 1000, 1300), (2 * 9973, 0, 2000)]:
        T, H = parse(out([BIN, 'data+lpf', str(a), str(hi)] + ([str(lo)] if lo else [])))
        bT, bH = brute(a, lo, hi)
        for k in set(T) | set(bT):
            r = T.get(k, [0] * 6); e = bT[k]
            assert abs(r[0] - e['MO']) < 1e-5 and abs(r[1] - e['Mw']) < 1e-5, (a, k, r[0], e['MO'])
            assert r[4] == e['PO'] and r[5] == e['Pw']


def test_lam_mode():
    """+lam (exp240): the lambda(p+a)-weighted largest-factor histogram against sympy; all other lines unchanged."""
    for a, lo, hi in [(2, 10 ** 9, 10 ** 9 + 30000), (-1, 0, 20000), (30, 10 ** 12, 10 ** 12 + 20000)]:
        tail = [str(hi)] + ([str(lo)] if lo else [])
        lam = out([BIN, 'data+lpf+lam', str(a)] + tail)
        plain = out([BIN, 'data+lpf', str(a)] + tail)
        assert [l for l in numbers(lam) if not l.startswith('Q')] == numbers(plain)
        Q = {int(l.split()[2]): [float(v) for v in l.split()[3:]] for l in numbers(lam) if l.startswith('Q')}
        S = 2 * C2
        for l in primefactors(abs(a)):
            if l > 2: S *= (l - 1) / (l - 2)
        E = defaultdict(Counter)
        for n in range(max(3, lo + 1) | 1, hi + 1, 2):
            m = n + a
            if m < 2: continue
            f = factorint(m); sg = (-1) ** sum(f.values())
            w = 0.0 if any(l > 2 and a % l == 0 for l in f) else S
            for l in f:
                if l > 2 and a % l: w *= (l - 1) / (l - 2)
            ln = math.log(n); w /= ln
            big = max(f); b = NB if big == m else min(NB - 1, int(math.log(big) / ln * NB))
            E[b]['M'] += sg * w; E[b]['B'] += sg * 2 / ln; E[b]['P'] += sg * isprime(n)
        for b in set(Q) | set(E):
            r = Q.get(b, [0, 0, 0]); e = E[b]
            assert abs(r[0] - e['M']) < 1e-5 and abs(r[1] - e['B']) < 1e-5 and r[2] == e['P'], (a, b)
