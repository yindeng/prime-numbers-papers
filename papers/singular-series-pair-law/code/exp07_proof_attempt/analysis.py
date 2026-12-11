"""Remainder R(H) = F_excl(H) - (sum of cusp-model sums), and the comparison of F_doc with the closed form.

usage: python3 analysis.py LOG2N pattern [pattern ...]     e.g.  python3 analysis.py 30 0,2 0,6 0,2,6
Writes results_<LOG2N>.json and prints tables."""
import sys, json, math
import numpy as np
from an import *
from cusp import polys, mult
from mpmath import factorial


def analyse(N, D):
    S, ap = polys(D)
    k = len(D)
    dd = diffs(D)
    series = Series("s", N, D)
    grid = Hgrid(N)
    rows = []
    for H in grid:
        Fx = F_excl(series, H)
        P = principal(N, D, H)
        Fdoc = Fx - sum(1 - mpf(abs(h0)) / H for h0 in dd)
        L = log(mpf(H))
        closed = sum(sum(c * L**j for j, c in enumerate(p)) for p in ap.values())
        rows.append((H, float(Fx - P), float(Fdoc), float(closed), float(Fdoc - closed)))
    tp = [sum(p[j] for p in ap.values() if j < len(p)) for j in range(k + 1)]
    B = [float(-S * tp[j] * factorial(j)) for j in range(k, -1, -1)]      # coefficients of L^j/j!, j = k..0
    return {"D": list(D), "S": float(S), "B": B, "rows": rows,
            "cusps": {str(h): [float(x) for x in p] for h, p in ap.items()}}


def bands(rows, col, lo0=10, step=2):
    lg = np.log2(np.array([r[0] for r in rows], float))
    v = np.array([r[col] for r in rows])
    out = []
    lo = lo0
    while lo < lg.max() - 0.01:
        sel = (lg >= lo) & (lg < lo + step)
        if sel.any():
            out.append((lo, lo + step, float(np.sqrt(np.mean(v[sel] ** 2))), float(np.max(np.abs(v[sel])))))
        lo += step
    return out


if __name__ == "__main__":
    lg = int(sys.argv[1]); N = 1 << lg
    import os
    rf = "results_%d.json" % lg
    res = json.load(open(rf)) if os.path.exists(rf) else {}
    for a in sys.argv[2:]:
        D = tuple(int(x) for x in a.split(","))
        r = analyse(N, D)
        res[a] = r
        print("\n== D =", D, " S =", "%.7f" % r["S"])
        print("   -S*F_doc ~ sum_j B_j L^j/j!,  B_k..B_0 =", " ".join("%.5f" % b for b in r["B"]))
        print("   R(H) by band (rms, max):")
        bd = bands(r["rows"], 1)
        for lo, hi, rms, mx in bd:
            print("     2^%d-2^%d  rms %.5f  max %.5f" % (lo, hi, rms, mx))
        x = np.array([(lo + hi) / 2 for lo, hi, _, _ in bd]); yv = np.log2([b[2] for b in bd])
        sl = np.polyfit(x[2:], yv[2:], 1)
        print("   decay exponent from band rms (H >= 2^14): %.3f" % (-sl[0]))
        r["bands"] = bd; r["decay"] = float(-sl[0])
        print("   F_doc vs closed form:")
        for H, R, Fd, cl, df in r["rows"]:
            e = math.log2(H)
            if abs(e - round(e)) < 1e-9 and round(e) % 4 == 2 or H == r["rows"][-1][0]:
                print("     H=2^%-4.1f F_doc %.6f  closed %.6f  diff %+.6f   R %+.6f" % (e, Fd, cl, df, R))
        json.dump(res, open(rf, "w"))
