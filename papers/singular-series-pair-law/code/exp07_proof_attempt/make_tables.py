"""Markdown tables and the figure for the note, from results_30.json."""
import json, math, sys
import numpy as np

res = json.load(open("results_30.json"))
order = ["0,2", "0,4", "0,6", "0,10", "0,30", "0,2,6", "0,6,12", "0,2,6,8"]
order = [o for o in order if o in res]
name = {"0,2": "Twins $(0,2)$", "0,4": "Cousins $(0,4)$", "0,6": "Pairs $(0,6)$", "0,10": "Pairs $(0,10)$",
        "0,30": "Pairs $(0,30)$", "0,2,6": "Triplets $(0,2,6)$", "0,6,12": "Triplets $(0,6,12)$",
        "0,2,6,8": "Quadruplets $(0,2,6,8)$"}


def poly_str(B):
    k = len(B) - 1
    out = []
    for i, b in enumerate(B):
        j = k - i
        f = math.factorial(j)
        if j == k:
            out.append("L^%d/%d" % (j, f) if j > 1 else "L")
        elif j >= 2:
            out.append("%.4f\\,L^%d%s" % (b, j, "/%d" % f if f > 1 else ""))
        elif j == 1:
            out.append("%.4f\\,L" % b)
        else:
            out.append("%.4f" % b)
    return "$" + "+".join(out) + "$"


print("| Pattern | $\\mathfrak S(D)$ | $-\\mathfrak S(D)\\,Q_D(L)$ |")
print("|---|---:|---|")
for o in order:
    r = res[o]
    print("| %s | %.6f | %s |" % (name[o], r["S"], poly_str(r["B"])))

print()
print("| Pattern | $F_D(2^{30})$, exact sum | $Q_D(\\ln 2^{30})$ | Difference | RMS of $R_D$, $2^{14}$–$2^{18}$ | $2^{22}$–$2^{26}$ | $2^{26}$–$2^{30}$ | Largest $|R_D|$, $2^{26}$–$2^{30}$ |")
print("|---|---:|---:|---:|---:|---:|---:|---:|")
for o in order:
    r = res[o]
    rows = r["rows"]
    lg = np.log2(np.array([x[0] for x in rows], float)); R = np.array([x[1] for x in rows])

    def rms(a, b):
        s = (lg >= a) & (lg < b + 1e-9)
        return math.sqrt(float(np.mean(R[s] ** 2)))
    s = (lg >= 26)
    H, Rl, Fd, cl, df = rows[-1]
    print("| %s | %.4f | %.4f | %+.5f | %.4f | %.4f | %.4f | %.4f |" % (name[o], Fd, cl, df, rms(14, 18), rms(22, 26), rms(26, 30), float(np.max(np.abs(R[s])))))

print()
print("decay exponents:", {o: round(res[o]["decay"], 2) for o in order})
# pooled decay: relative remainder
for o in order:
    rows = res[o]["rows"]
    print(o, "rel |R/F| at top band: %.2e" % (max(abs(x[1]) for x in rows if x[0] >= 2**26) / abs(rows[-1][2])))

if "--fig" in sys.argv:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=150)
    cols = ["#2a78d6", "#1baf9a", "#eda100", "#c0504d", "#7e57c2", "#444444", "#8d6e63", "#d81b60"]
    for o, c in zip(order, cols):
        rows = res[o]["rows"]
        lg = np.log2(np.array([x[0] for x in rows], float)); R = np.abs(np.array([x[1] for x in rows]))
        xs, ys = [], []
        for a in np.arange(10, 30, 1.0):
            s = (lg >= a) & (lg < a + 1)
            if s.any():
                xs.append(a + 0.5); ys.append(math.sqrt(float(np.mean(R[s] ** 2))))
        ax.plot(xs, ys, "-o", ms=3, lw=1.3, color=c, label=name[o].replace("$", ""))
    x = np.array([10, 30.0]); ax.plot(x, 2.0 * 2 ** (-x / 3), "k--", lw=0.8, label="slope −1/3")
    ax.set_yscale("log"); ax.set_xlabel("log2 H"); ax.set_ylabel("RMS of R_D(H) per octave")
    ax.set_title("Remainder after subtracting the cusp models"); ax.grid(alpha=0.25, which="both"); ax.legend(fontsize=7, ncol=2)
    fig.tight_layout(); fig.savefig("fig9_remainder.png")
    print("figure written")
