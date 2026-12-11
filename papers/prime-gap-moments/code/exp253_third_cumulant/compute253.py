"""Exp 253: K3(t) from sums253 (C), with checks against primelab.gaptail and a brute-force product.
Usage: python3 compute253.py   (builds ./sums253 if missing; writes sums253_out.txt, k3_253.txt)"""
import os, sys, subprocess, itertools
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto
from primelab.gaptail import tail_const, singular_tables, cumulant_sums

KMAX = 1298
TMAX = 1300


def brute_sg(D, ps):
    m = len(D); v = 1.0
    for l in ps:
        nu = len({x % l for x in D})
        v *= (1 - nu / l) / (1 - 1 / l) ** m
    return v


def main():
    print(provenance_line())
    big = primes_upto(2 * 10**8); b5 = big[big >= 5]
    Cs = [tail_const(m, b5) for m in (2, 3, 4)]
    print("C2' C3' C4' =", " ".join(f"{c:.15g}" for c in Cs))
    if not os.path.exists('sums253'):
        subprocess.run(['gcc', '-O3', '-march=native', '-fopenmp', '-o', 'sums253', 'sums253.c', '-lm'], check=True)
    out = subprocess.run(['./sums253', str(KMAX)] + [repr(float(c)) for c in Cs], check=True,
                         capture_output=True, text=True).stdout
    open('sums253_out.txt', 'w').write(provenance_line() + '\n' + out)
    a = np.array([[float(x) for x in line.split()] for line in out.split('\n') if line.strip()])
    k, T2, T3, T4 = a.T
    # check 1: T2, T3 against gaptail's numpy tables (exp 252's code)
    C2, C3, ks, S2, S3 = singular_tables(TMAX, TMAX, 2 * 10**8)
    assert np.array_equal(ks, k.astype(int))
    T3py = np.array([S3[:i, i].sum() for i in range(ks.size)])
    e2 = np.max(np.abs(T2 / S2 - 1)); nz = T3py > 0
    assert np.all(T3[~nz] == 0)
    e3 = np.max(np.abs(T3[nz] / T3py[nz] - 1))
    print(f"check T2 vs gaptail: max rel {e2:.2e};  T3: max rel {e3:.2e}")
    assert e2 < 1e-9 and e3 < 1e-9
    # check 2: T4 for k <= 40 against a brute-force product over primes <= 1e6
    ps = primes_upto(10**6)
    worst = 0.0
    for kk in range(6, 42, 2):
        ref = sum(brute_sg((0, k1, k2, kk), ps) for k1, k2 in itertools.combinations(range(2, kk, 2), 2))
        got = T4[list(k).index(kk)]
        worst = max(worst, abs(got - ref) / max(abs(ref), 1e-12))
    print(f"check T4 (k <= 40) vs brute product: max rel {worst:.2e}")
    assert worst < 1e-5
    # K3(t) for even t = k+2
    S2c, S3c, S4c = np.cumsum(T2), np.cumsum(T3), np.cumsum(T4)
    K3 = 6 * S4c - 6 * S3c * S2c + 2 * S2c ** 3
    ts = k.astype(int) + 2
    with open('k3_253.txt', 'w') as f:
        f.write(provenance_line() + '\n# t S2 S3 S4 K3 K3/(t ln^2 t)\n')
        for t, s2, s3, s4, k3 in zip(ts, S2c, S3c, S4c, K3):
            f.write(f"{t} {s2:.15g} {s3:.15g} {s4:.17g} {k3:.10g} {k3/(t*np.log(t)**2):.6f}\n")
    for t in (10, 20, 40, 100, 200, 400, 600, 800, 1000, 1300):
        i = np.searchsorted(ts, t)
        print(f"t={t}: K3={K3[i]:.6g}  K3/(t ln^2 t)={K3[i]/(t*np.log(t)**2):.4f}  scale 2*S2^3={2*S2c[i]**3:.3g}")


if __name__ == '__main__':
    main()
