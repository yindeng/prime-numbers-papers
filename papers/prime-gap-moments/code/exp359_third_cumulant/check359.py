"""Exp 359: check count359 against a numpy sieve on an unregistered range. Usage: python3 check359.py"""
import os, sys, subprocess
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab.sieve import primes_upto
X, R, Hs = 5 * 10**7, 2 * 10**6, [30, 100, 3000]
out = subprocess.run(['./count359', str(X), str(R), '7', ','.join(map(str, Hs))], capture_output=True, text=True, check=True).stdout
got = {}
for l in out.split('\n'):
    if l.strip():
        v = list(map(int, l.split())); got.setdefault(v[0], np.zeros(5, dtype=object)); got[v[0]] += np.array(v[2:], dtype=object)
p = primes_upto(X + R + 4000); isp = np.zeros(X + R + 4002, dtype=np.int64); isp[p] = 1; c = np.concatenate([[0], np.cumsum(isp)])
for H in Hs:
    s = max(1, H // 10); xs = np.arange(X, X + R, s); N = (c[xs + H + 1] - c[xs + 1]).astype(object)
    ref = np.array([len(N), N.sum(), (N**2).sum(), (N**3).sum(), (N**4).sum()], dtype=object)
    print(H, 'match' if np.array_equal(ref, got[H]) else ('MISMATCH', ref, got[H]))
