"""Exp 496, post hoc: the observed minimal polynomials, in closed form, and their largest roots for large k.
   a = 2^k + 1:  (z - 1)(z^{k+1} - z + 2)
   a = 2^k - 1:  (z - 1) Q_k(z),  Q_k = z^k - z^{k-1} + ... + (-1)^{k-1} z + 2(-1)^k,  (z + 1) Q_k = z^{k+1} + (-1)^k (z + 2)
Step 1 checks the closed forms against every POLY line of kry496_out.txt. Step 2 computes k*log2(max |root|) for
k up to 4096 (numpy roots to k = 256; for larger k, Newton from the predicted root near the real axis, refined over
the candidate roots closest to z = +-1, whose modulus is largest because |z -+ 2| is largest there).
Step 3 compares with the two-term expansion of the real root (when it exists):
   r^{k+1} = r + 2  ->  k log2 r = log2 3 - (2/3) log2 3 / k + O(1/k^2).
Also the bound used in the note: any root with |z| > 1 has |z|^{k+1} <= |z| + 2, so |z| <= r_k, the real root of r^{k+1} = r + 2;
'RK' prints k log2 r_k.
Usage: python3 asym496.py > asym496_out.txt"""
import re
import numpy as np


def coeffs(k, s):
    if s == 1:
        P = [1] + [0] * (k - 1) + [-1, 2]                    # z^{k+1} - z + 2
    else:
        P = [(-1) ** (k - j) for j in range(k, 0, -1)] + [2 * (-1) ** k]
    return np.polymul([1, -1], P).astype(int).tolist()


def top_root_numpy(k, s):
    """max |root| of the non-(z-1) factor, by numpy.roots."""
    P = [1] + [0] * (k - 1) + [-1, 2] if s == 1 else np.polydiv(np.array([1] + [0] * (k - 1) + [(-1) ** k, 2 * (-1) ** k], float), [1, 1])[0]
    return max(abs(np.roots(P)))


def top_root_newton(k, s):
    """Roots of z^{k+1} = g(z), g = z - 2 (s = +1) or -(-1)^k (z + 2) (s = -1). |g| <= 3 on the unit disc and is
    largest at z0 = -1 (s = +1) or +1 (s = -1), so the largest roots sit on the branches z = g^{1/(k+1)} nearest z0:
    start Newton at 3^{1/(k+1)} e^{i th_m} for the 9 branch angles th_m closest to arg z0."""
    g = (lambda z: z - 2) if s == 1 else (lambda z: -(-1) ** k * (z + 2))
    dg = 1.0 if s == 1 else -(-1) ** k
    z0 = -1.0 if s == 1 else 1.0
    ag, a0 = np.angle(g(z0 + 0j)), np.angle(z0 + 0j)
    mstar = int(round(((k + 1) * a0 - ag) / (2 * np.pi)))
    best = 0.0
    for m in range(mstar - 4, mstar + 5):
        z = 3 ** (1 / (k + 1)) * np.exp(1j * (ag + 2 * np.pi * m) / (k + 1))
        for _ in range(100):
            z = z - (z ** (k + 1) - g(z)) / ((k + 1) * z ** k - dg)
        if abs(z ** (k + 1) - g(z)) < 1e-9: best = max(best, abs(z))
    return best


def top_root(k, s):
    return top_root_numpy(k, s) if k <= 256 else top_root_newton(k, s)


def main():
    seen = {}
    for l in open('kry496_out.txt'):
        m = re.match(r'POLY a=(\d+) coeffs=(\[[-\d, ]+\])', l)
        if m: seen[int(m.group(1))] = eval(m.group(2))
    bad = 0
    for a, C in sorted(seen.items()):
        k = (a + 1).bit_length() - 1; s = a - 2 ** k
        bad += coeffs(k, s) != C
    print('CLOSED-FORM check against kry496_out.txt: %d polynomials, %d mismatches' % (len(seen), bad))
    L3 = np.log2(3); c1 = 2 * L3 / 3
    for k in [8, 16, 24, 32, 48, 64, 96, 128, 192, 256, 512, 1024, 2048, 4096]:
        vals = [k * np.log2(top_root(k, s)) for s in (-1, 1)]
        print('ASYM k=%d k*eff*(2^k-1)=%.6f k*eff*(2^k+1)=%.6f log2(3)-c1/k=%.6f  log2(3)-k*eff*: %.3e %.3e' % (
            k, vals[0], vals[1], L3 - c1 / k, L3 - vals[0], L3 - vals[1]))
    for k in (24, 101, 200, 255, 256):      # numpy vs Newton cross-check (k <= 256 uses numpy)
        print('CROSS k=%d ' % k + ' '.join('s=%+d numpy=%.12f newton=%.12f' % (s, top_root_numpy(k, s), top_root_newton(k, s)) for s in (-1, 1)))
    print('c1 = (2/3) log2 3 = %.6f' % c1)
    from scipy.optimize import brentq
    for k in [8, 16, 24, 64, 256, 4096]:
        r = brentq(lambda r: (k + 1) * np.log(r) - np.log(r + 2), 1.0 + 1e-15, 3.0)
        print('RK k=%d k*log2(r_k)=%.6f' % (k, k * np.log2(r)))


if __name__ == '__main__':
    main()
