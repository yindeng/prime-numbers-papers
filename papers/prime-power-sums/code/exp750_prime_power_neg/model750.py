"""exp 750 model: explicit-formula curve and RH+LI densities for E_k(x) = (pi_k(x) - li(x^{k+1})) log x
/ x^{k+1/2}, pi_k = sum_{p<=x} p^k, for fractional/negative k. Logic copied from exp 644's model644.py
(origin noted); only the k list and the table columns differ. k = -1/2 is singular (excluded).
usage: python3 model750.py zeros750.txt out750.txt [nzeros] [lo]"""
import sys, math, numpy as np, mpmath as mp
Z = np.array([float(l.split()[1]) for l in open(sys.argv[1])])
if len(sys.argv) > 3: Z = Z[:int(sys.argv[3])]
T = Z[-1]
KS = [-0.25, -0.40, -0.60, -0.75, -0.90]

def li(y): return float(mp.li(y))

def pred(x, k):
    L = math.log(x); s = 0.5 + k + 1j * Z; sl = s * L
    w = np.exp(1j * Z * L) / s * (1 + 1 / sl + 2 / sl ** 2)
    bias = -(0.5 * li(x ** (k + 0.5)) + li(x ** (k + 1 / 3)) / 3) * L / x ** (k + 0.5)
    return bias - 2 * w.real.sum()

def density(k, n=200000, seed=750):
    rng = np.random.default_rng(seed + int(round(-100 * k)))
    a = 2 / np.abs(0.5 + k + 1j * Z)
    tailvar = (1 / math.pi) * math.log(T / (2 * math.pi)) / T
    acc = np.zeros(n)
    for i in range(0, len(Z), 200):
        th = rng.uniform(0, 2 * np.pi, (n, len(Z[i:i + 200]))); acc += (np.cos(th) * a[i:i + 200]).sum(1)
    acc += rng.normal(0, math.sqrt(tailvar), n)
    thr = 1 / (2 * k + 1)
    d = (acc > thr).mean()
    return d, math.sqrt(d * (1 - d) / n), acc.var()

if __name__ == "__main__":
    print(f"zeros used {len(Z)} (T = {T:.1f})")
    print(f"# k   bias=1/(2k+1)   wave_var   RH+LI density delta_k")
    for k in KS:
        d, se, v = density(k)
        print(f"k={k:+.2f}: 1/(2k+1) = {1/(2*k+1):+8.4f}   var {v:.4f}   delta_k = {d:.4f} +- {se:.4f}")
    if len(sys.argv) > 2:
        rows = [l.split() for l in open(sys.argv[2]) if l.startswith('x ')]
        lo = float(sys.argv[4]) if len(sys.argv) > 4 else 1e7
        print(f"\n# explicit-formula fit, x >= {lo:.0e}")
        for j, k in enumerate(KS):
            r = []; agree = 0; tot = 0; pos_o = 0
            for row in rows:
                x = float(row[1])
                if x < lo: continue
                e = float(row[2 + j]); p = pred(x, k); r.append(e - p)
                if abs(p) > 0.05: tot += 1; agree += (e > 0) == (p > 0)
                pos_o += e > 0
            r = np.array(r)
            print(f"k={k:+.2f}: n {len(r)} mean {r.mean():+.4f} rms {math.sqrt((r**2).mean()):.4f}; "
                  f"sign-agree |pred|>0.05: {agree}/{tot}; grid share obs {pos_o/len(r):.4f}")
