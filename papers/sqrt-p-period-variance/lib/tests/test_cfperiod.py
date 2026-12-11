"""cfperiod (moved from exp683 cf683.c; period recursion from exp639 cf639.c) against known CF periods
of sqrt(p), a brute-force reduced-state count T, and the D = log eps - lambda*l formula."""
import os, subprocess, math
from sympy import primerange

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, '..', 'primelab', 'cfperiod')
LAM = math.pi * math.pi / (12 * math.log(2))


def run(lo, hi, step, *extra):
    out = subprocess.run([BIN, str(lo), str(hi), str(step), *extra], capture_output=True, text=True, check=True).stdout
    return [l.split() for l in out.splitlines()]


def brute_cycles(p):
    """Number of orbits of the reduction map on the reduced states of disc 4p."""
    a0 = int(math.isqrt(p))
    states = set()
    for P in range(1, a0 + 1):
        n = p - P * P
        for Q in range(1, n + 1):
            if n % Q == 0 and a0 - P < Q <= a0 + P:
                states.add((P, Q))
    succ = {}
    for (P, Q) in states:
        a = (a0 + P) // Q
        Pn = a * Q - P; Qn = (p - Pn * Pn) // Q
        succ[(P, Q)] = (Pn, Qn)
    seen = set(); cyc = 0
    for s in states:
        if s in seen:
            continue
        cyc += 1; j = s
        while j in states and j not in seen:
            seen.add(j); j = succ[j]
    return cyc


def cf_len_and_logeps(p):
    a0 = int(math.isqrt(p))
    P, Q = a0, p - a0 * a0
    if Q == 1:
        return 1, math.log(a0 + math.sqrt(p))
    l, tot = 0, 0.0
    while True:
        a = (a0 + P) // Q
        tot += math.log((P + math.sqrt(p)) / Q)
        l += 1
        Pn = a * Q - P; Qn = (p - Pn * Pn) // Q; P, Q = Pn, Qn
        if Q == 1:
            tot += math.log(P + math.sqrt(p)); l += 1; break
    return l, tot


def brute_T(p):
    a0 = int(math.isqrt(p)); T = 0
    for P in range(1, a0 + 1):
        n = p - P * P
        for Q in range(1, n + 1):
            if n % Q == 0 and a0 - P < Q <= a0 + P:
                T += 1
    return T


def test_known_periods():
    # A003285-style CF period lengths of sqrt(p)
    want = {3: 2, 5: 1, 7: 4, 11: 2, 13: 5, 19: 6, 23: 4, 31: 8, 43: 10}
    got = {int(r[0]): int(r[1]) for r in run(2, 50, 1)}
    for p, l in want.items():
        assert got[p] == l, (p, got[p], l)


def test_length_T_and_D_against_brute():
    rows = run(2, 2000, 1)
    primes = set(primerange(3, 2000))  # the scan is over odd numbers, so p=2 is excluded by design
    seen = set()
    for r in rows:
        p, l, T, D = int(r[0]), int(r[1]), int(r[2]), float(r[3])
        assert p in primes
        seen.add(p)
        bl, logeps = cf_len_and_logeps(p)
        assert l == bl, (p, l, bl)
        assert T == brute_T(p), (p, T, brute_T(p))
        assert abs(D - (logeps - LAM * l)) < 1e-4, (p, D, logeps - LAM * l)
    # step 1 visits every prime in range
    assert seen == primes


def test_step_subsamples():
    all_rows = run(2, 500, 1)
    every3 = run(2, 500, 3)
    assert [all_rows[i] for i in range(0, len(all_rows), 3)] == every3


def test_cyc_option_default_unchanged():
    # the "cyc" 4th arg must leave columns 1-4 byte-identical to the default output
    default = run(2, 2000, 1)
    cyc = run(2, 2000, 1, 'cyc')
    assert [r[:4] for r in cyc] == default


def test_cyc_cycle_count_against_brute():
    rows = run(2, 2000, 1, 'cyc')
    for r in rows:
        p, l, hc = int(r[0]), int(r[1]), int(r[4])
        assert hc == brute_cycles(p), (p, hc, brute_cycles(p))
        # exact parity identity (exp 753): cycle count is odd iff the period length is even
        assert (hc % 2 == 1) == (l % 2 == 0), (p, hc, l)
