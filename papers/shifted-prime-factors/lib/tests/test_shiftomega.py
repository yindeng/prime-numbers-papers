"""shiftomega (C, moved from exp232 cnt232.c; window option x0 new in exp235): Omega/omega of p+2 over primes p in
(x0, X] and the per-integer HL model, against sympy, and segment-boundary consistency."""
import os, subprocess, math
from collections import Counter, defaultdict
from sympy import factorint, isprime

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'shiftomega')
C2 = 0.66016181584686957392781211


def run(mode, bands, x0=None):
    args = [BIN, mode, ','.join(map(str, bands))] + ([] if x0 is None else [str(x0)])
    out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    t = defaultdict(dict)
    for line in out.splitlines():
        if line.startswith('#'): continue
        a = line.split()
        t[int(a[0])][int(a[1])] = [float(v) for v in a[2:]]
    return t


def brute(lo, hi):
    """p in (lo, hi], p odd prime: (P_Omega, P_omega, M_Omega, M_omega)."""
    P, Pw, M, Mw = Counter(), Counter(), Counter(), Counter()
    for m in range(max(5, lo + 3) | 1, hi + 3, 2):
        f = factorint(m); h = 1.0
        for l in f: h *= (l - 1) / (l - 2)
        w = 2 * C2 * h / math.log(m - 2)
        k, kd = sum(f.values()), len(f)
        M[k] += w; Mw[kd] += w
        if isprime(m - 2): P[k] += 1; Pw[kd] += 1
    return P, Pw, M, Mw


def check(t, band, lo, hi):
    P, Pw, M, Mw = brute(lo, hi)
    rows = t[band]
    for k in set(P) | set(M) | set(rows):
        r = rows.get(k, [0] * 6)
        assert r[4] == P[k] and r[5] == Pw[k]
        assert abs(r[0] - M[k]) < 1e-6 * max(1, M[k]) and abs(r[1] - Mw[k]) < 1e-6 * max(1, Mw[k])


def test_from_zero_against_sympy():
    t = run('data', [1000, 50000])
    check(t, 1000, 0, 1000); check(t, 50000, 1000, 50000)


def test_window_against_sympy():
    x0 = 10 ** 12 - 7
    t = run('data', [x0 + 20000, x0 + 60000], x0)
    check(t, x0 + 20000, x0, x0 + 20000); check(t, x0 + 60000, x0 + 20000, x0 + 60000)


def test_model_mode_has_no_data():
    t = run('model', [10 ** 5])
    assert t[10 ** 5] and all(len(r) == 4 for r in t[10 ** 5].values())  # no data columns


def test_segment_boundaries():
    """one window (several segments) = two half windows with different segment alignment."""
    x0, N = 10 ** 10 + 1, 30_000_000
    a = run('data', [x0 + N], x0)[x0 + N]
    b1 = run('data', [x0 + N // 2], x0)[x0 + N // 2]
    b2 = run('data', [x0 + N], x0 + N // 2)[x0 + N]
    for k in set(a) | set(b1) | set(b2):
        s = [b1.get(k, [0] * 6)[i] + b2.get(k, [0] * 6)[i] for i in range(6)]
        assert a[k][4] == s[4] and a[k][5] == s[5]
        assert abs(a[k][0] - s[0]) < 1e-5 + 1e-9 * s[0]  # output has 6 decimals


def run_lpf(mode, bands, x0=None):
    args = [BIN, mode, ','.join(map(str, bands))] + ([] if x0 is None else [str(x0)])
    out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
    H = defaultdict(dict); rest = []
    for line in out.splitlines():
        if line.startswith('L '):
            a = line.split(); H[int(a[1])][int(a[2])] = [float(v) for v in a[3:]]
        else:
            rest.append(line)
    return H, rest


def test_lpf_mode_against_sympy():
    """exp236 '+lpf' modes: histogram of u = log P+(p+2) / log p against sympy; first table unchanged."""
    NB = 1000
    x0 = 10 ** 12 - 7; X = x0 + 30000
    H, rest = run_lpf('data+lpf', [X], x0)
    plain = subprocess.run([BIN, 'data', str(X), str(x0)], check=True, capture_output=True, text=True).stdout
    assert [l for l in rest if not l.startswith('# shiftomega') and not l.startswith('# largest')] == \
           [l for l in plain.splitlines() if not l.startswith('# shiftomega')]
    HM, HB, HP = Counter(), Counter(), Counter()
    for m in range(max(5, x0 + 3) | 1, X + 3, 2):
        f = factorint(m); h = 1.0
        for l in f: h *= (l - 1) / (l - 2)
        lp = math.log(m - 2); big = max(f)
        b = NB if big == m else min(NB - 1, int(math.log(big) / lp * NB))
        HM[b] += 2 * C2 * h / lp; HB[b] += 2 / lp
        if isprime(m - 2): HP[b] += 1
    for b in set(HM) | set(H[X]):
        r = H[X].get(b, [0, 0, 0])
        assert r[2] == HP[b] and abs(r[0] - HM[b]) < 1e-5 and abs(r[1] - HB[b]) < 1e-5
    # model+lpf: same histogram, no data column
    Hm, _ = run_lpf('model+lpf', [X], x0)
    assert all(len(v) == 2 and abs(v[0] - H[X][b][0]) < 1e-9 for b, v in Hm[X].items())
