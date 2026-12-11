"""Exp 269 analysis of run269_*.txt against pred269.txt.
Usage: PYTHONPATH=../../lib python3 analyze269.py -> analyze269_out.txt"""
import math
import numpy as np

FILES = [("3/2", "run269_3_2.txt"), ("4/3", "run269_4_3.txt"),
         ("sqrt2", "run269_sqrt2.txt"), ("pi/2", "run269_pi2.txt")]


def z(obs, pred):
    """Registered statistic (pred269.txt). Its dispersion is estimated from the
    same residuals as the tested mean, so |z| <= sqrt(#blocks) = 10 always
    (Cauchy-Schwarz; found in review). Kept for grading only."""
    d = obs - pred
    phi = float(np.mean(d ** 2 / pred))
    return (obs.sum() - pred.sum()) / math.sqrt(phi * pred.sum()), phi


def z_centered(obs, pred, nvals, detrend=False):
    """Dispersion from residuals after removing the mean relative deficit
    (and, if detrend, a deficit linear in n^(-1/4)), so the noise estimate is
    separate from the tested mean."""
    r = obs / pred - 1
    X = np.ones((len(r), 1)) if not detrend else np.column_stack([np.ones(len(r)), nvals ** -0.25])
    w = pred
    beta = np.linalg.lstsq(X * np.sqrt(w)[:, None], r * np.sqrt(w), rcond=None)[0]
    res = (r - X @ beta) * pred
    phi = float(np.sum(res ** 2 / pred) / (len(r) - X.shape[1]))
    return (obs.sum() - pred.sum()) / math.sqrt(phi * pred.sum()), phi


if __name__ == "__main__":
    from primelab import provenance_line
    print(provenance_line())
    for c, f in FILES:
        A = np.loadtxt(f)
        A = A[A[:, 1] > 0]
        npr, hp, mp, nt, ht, mt, ng = (A[:, i] for i in range(1, 8))
        print(f"c={c}: blocks={len(A)} guard recomputes={int(ng.sum())}")
        for lab, o, h, m in (("primes", npr, hp, mp), ("pairs a,a+2", nt, ht, mt)):
            zh, ph = z(o, h)
            zm, pm = z(o, m)
            nv = (A[:, 0] + 0.5) * 1e7
            zhc, phc = z_centered(o, h, nv)
            zht, pht = z_centered(o, h, nv, detrend=True)
            zmc, pmc = z_centered(o, m, nv)
            print(f"  {lab:12s} N={int(o.sum()):>11,}  HL={h.sum():>14,.1f} ({o.sum()/h.sum()-1:+.4%}, z={zh:+.2f}, phi={ph:.2f})"
                  f"  mloc={m.sum():>14,.1f} ({o.sum()/m.sum()-1:+.4%}, z={zm:+.2f})")
            print(f"  {'':12s} separate noise estimate: z_HL centred={zhc:+.2f} (phi={phc:.2f}), detrended={zht:+.2f} (phi={pht:.2f});"
                  f" z_mloc centred={zmc:+.2f} (phi={pmc:.2f})")
        # height dependence for primes: first, middle, last decile of blocks
        for name, sl in (("n<1e8", slice(0, 10)), ("n in [4.5e8,5.5e8)", slice(45, 55)), ("n>=9e8", slice(90, 100))):
            print(f"    {name:20s} primes/HL-1 = {npr[sl].sum()/hp[sl].sum()-1:+.4%}   primes/mloc-1 = {npr[sl].sum()/mp[sl].sum()-1:+.4%}")
