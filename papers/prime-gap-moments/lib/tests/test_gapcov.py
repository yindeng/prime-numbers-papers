"""Tests for primelab/gapcov (exp 499's gapcov499.c, moved by exp 504; option p added by exp 504)."""
import os, subprocess
import numpy as np
from primelab.sieve import primes_upto

BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'primelab', 'gapcov')


def run(A, B, NB, *opt):
    out = subprocess.run([BIN, str(A), str(B), str(NB)] + list(opt), check=True, capture_output=True, text=True).stdout
    rows = [l.split() for l in out.strip().split('\n')]
    ints = [sum(int(r[4 + i]) for r in rows) for i in range(9)]
    extra = [sum(int(r[14 + i]) for r in rows) for i in range(2)] if opt else []
    return ints, extra, rows


def test_exact_against_numpy_and_block_invariance():
    A, B = 10**7, 13 * 10**6
    p = primes_upto(B + 5000).astype(np.int64); g = np.diff(p)
    i = np.nonzero((p[:-1] >= A) & (p[:-1] < B))[0]
    ref = [len(i), int(g[i].sum()), int((g[i]**2).sum())] + [int((g[i]*g[i + j]).sum()) for j in range(1, 7)]
    ref_p = [int((g[i]**3).sum()), int((g[i]**4).sum())]
    for NB in (1, 3):
        ints, extra, _ = run(A, B, NB, 'p')
        assert ints == ref and extra == ref_p
    ints, extra, rows = run(A, B, 3)                     # default output: unchanged (14 columns), same sums
    assert ints == ref and extra == [] and all(len(r) == 14 for r in rows)


def test_histograms_option_j():
    A, B = 10**7, 11 * 10**6
    p = primes_upto(B + 5000).astype(np.int64); g = np.diff(p)
    i = np.nonzero((p[:-1] >= A) & (p[:-1] < B))[0]
    out = subprocess.run([BIN, str(A), str(B), '3', 'j'], check=True, capture_output=True, text=True).stdout
    h1 = {}; h2 = {}
    for l in out.split('\n'):
        f = l.split()
        if f and f[0] == 'h1': h1[int(f[2])] = h1.get(int(f[2]), 0) + int(f[3])
        if f and f[0] == 'h2': h2[(int(f[2]), int(f[3]))] = h2.get((int(f[2]), int(f[3])), 0) + int(f[4])
    r1 = {}; r2 = {}
    for n in i:
        if g[n] < 128: r1[int(g[n])] = r1.get(int(g[n]), 0) + 1
        if g[n] + g[n + 1] < 128: r2[(int(g[n]), int(g[n + 1]))] = r2.get((int(g[n]), int(g[n + 1])), 0) + 1
    assert h1 == r1 and h2 == r2


def test_three_gap_histograms_option_t():
    """Option t (exp 518): histograms of (g_n, g_{n+1}, g_{n+2}) with sum < 64, against numpy; j output unchanged."""
    A, B = 10**7, 11 * 10**6
    p = primes_upto(B + 5000).astype(np.int64); g = np.diff(p)
    i = np.nonzero((p[:-1] >= A) & (p[:-1] < B))[0]
    out_t = subprocess.run([BIN, str(A), str(B), '3', 'jt'], check=True, capture_output=True, text=True).stdout
    out_j = subprocess.run([BIN, str(A), str(B), '3', 'j'], check=True, capture_output=True, text=True).stdout
    assert [l for l in out_t.split('\n') if not l.startswith('h3')] == out_j.split('\n')
    h3 = {}
    for l in out_t.split('\n'):
        f = l.split()
        if f and f[0] == 'h3': k = (int(f[2]), int(f[3]), int(f[4])); h3[k] = h3.get(k, 0) + int(f[5])
    r3 = {}
    for n in i:
        if g[n] + g[n + 1] + g[n + 2] < 64:
            k = (int(g[n]), int(g[n + 1]), int(g[n + 2])); r3[k] = r3.get(k, 0) + 1
    assert h3 == r3


def test_wide_three_gap_histograms_option_w():
    """Option w (exp 525): three-gap histograms with sum < 96 against numpy; the part with sum < 64 equals option t."""
    A, B = 10**7, 11 * 10**6
    p = primes_upto(B + 5000).astype(np.int64); g = np.diff(p)
    i = np.nonzero((p[:-1] >= A) & (p[:-1] < B))[0]
    out = subprocess.run([BIN, str(A), str(B), '3', 'tw'], check=True, capture_output=True, text=True).stdout
    hw = {}; h3 = {}
    for l in out.split('\n'):
        f = l.split()
        if f and f[0] == 'h3w': k = (int(f[2]), int(f[3]), int(f[4])); hw[k] = hw.get(k, 0) + int(f[5])
        if f and f[0] == 'h3': k = (int(f[2]), int(f[3]), int(f[4])); h3[k] = h3.get(k, 0) + int(f[5])
    ref = {}
    for n in i:
        k = (int(g[n]), int(g[n + 1]), int(g[n + 2]))
        if sum(k) < 96: ref[k] = ref.get(k, 0) + 1
    assert hw == ref and any(sum(k) >= 64 for k in hw)
    assert {k: v for k, v in hw.items() if sum(k) < 64} == h3
