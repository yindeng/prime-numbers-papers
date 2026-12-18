"""Figures for the paper (exps 776-777). Reads the committed outputs in ../code as data; uses ../lib bsdprod.
Run from this folder (source/): python3 make_figs.py  (about 1 minute); writes figures/."""
import os, sys, math
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.special import exp1
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, os.path.join(ROOT, "lib"))
from primelab import bsdprod as B
E6 = os.path.join(ROOT, "code", "exp776_bsd_product"); E7 = os.path.join(ROOT, "code", "exp777_bsd_sym2_wave")
DATA, MODEL, INK, GRID = "#257de0", "#f47230", "#333333", "#e5e5e5"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#999999", "axes.labelcolor": INK, "xtick.color": INK,
                     "ytick.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
                     "axes.spines.top": False, "axes.spines.right": False, "lines.linewidth": 1.4})
data, lv, zs = B.load776(os.path.join(E6, "out776.txt"), os.path.join(E6, "lvals776.txt"), os.path.join(E6, "zeros776.txt"))
sym = {int(l.split()[0]): np.array([float(x) for x in l.split()[1:]]) for l in open(os.path.join(E7, "sym777.txt"))}
zeta = np.array([float(x) for x in open(os.path.join(E7, "zeta777.txt")).read().split()])
rk = {N: lv[N][0] for N in lv}
def D_of(N):
    x, L = data[N]; r, Lr, loc = lv[N]; return B.scaled_error(x, L, r, Lr, loc)
def Fx(g, t): return -2 * t * np.real(exp1(-1j * np.outer(t, g))).sum(1)
def Gp(g, t):
    a = 0.5 - 1j * g; return np.real(exp1(np.outer(t / 2, a)) - exp1(np.outer(t, a))).sum(1)

# Figure 1: D and the L(E,s) zero wave (smoothed sigma 0.05) for three curves
fig, axs = plt.subplots(3, 1, figsize=(6.5, 6.2), sharex=True)
for ax, N in zip(axs, (11435, 563, 5077)):
    t, D = D_of(N); Ds, k = B.smooth(D, 0.05); _, F2 = B.model(zs[N], t, 0.05)
    m = slice(k, len(t) - k); x = t[m] / math.log(10)
    ax.plot(x, D[m], color="#bbbbbb", lw=0.6, label="D (unsmoothed)")
    ax.plot(x, Ds[m], color=DATA, label="D, smoothed")
    ax.plot(x, F2[m], color=MODEL, ls="--", label="zero wave of L(E,s), no fit")
    ax.set_title(f"conductor {N}, rank {rk[N]}", loc="left", fontsize=9, color=INK)
    ax.set_ylabel("D")
fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncol=3, fontsize=8)
axs[-1].set_xlabel(r"$\log_{10} x$")
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig("figures/fig1_zero_wave.png", dpi=200)

# Figure 2: leftover R = D - Fx against the Sym^2 + zeta wave G (sigma 0.1)
fig, axs = plt.subplots(3, 1, figsize=(6.5, 6.2), sharex=True)
for ax, N in zip(axs, (435, 1904, 11197)):
    t, D = D_of(N); Ds, k = B.smooth(D, 0.1); Fs, _ = B.smooth(Fx(zs[N], t), 0.1)
    G = -t * Gp(zeta, t) + t * Gp(sym[N], t); Gs, _ = B.smooth(G, 0.1)
    m = (t >= math.log(1e4)); m[:k] = False; m[len(t) - k:] = False; x = t[m] / math.log(10)
    ax.plot(x, (Ds - Fs)[m], color=DATA, label="leftover D − (L(E,s) wave)")
    ax.plot(x, Gs[m], color=MODEL, ls="--", label="Sym² and ζ zero wave, no fit")
    ax.set_title(f"conductor {N}, rank {rk[N]}", loc="left", fontsize=9, color=INK); ax.set_ylabel("leftover")
fig.legend(*axs[0].get_legend_handles_labels(), frameon=False, loc="upper center", ncol=2, fontsize=8)
axs[-1].set_xlabel(r"$\log_{10} x$")
fig.tight_layout(rect=(0, 0, 1, 0.95)); fig.savefig("figures/fig2_sym2_wave.png", dpi=200)

# Figure 3: size of the wave sqrt(2 sum 1/g^2) against the first zero, by rank (small multiples by rank)
amp = [l.split() for l in open(os.path.join(E6, "amp776.txt")) if l[0] != "#"]
fig, axs = plt.subplots(1, 4, figsize=(6.5, 2.2), sharey=True, sharex=True)
for r, ax in enumerate(axs):
    g1 = [float(a[2]) for a in amp if int(a[1]) == r or (r == 3 and int(a[1]) == 4)]
    A = [float(a[4]) for a in amp if int(a[1]) == r or (r == 3 and int(a[1]) == 4)]
    ax.scatter(g1, A, s=14, color=DATA, edgecolors="white", linewidths=0.6)
    ax.set_title("rank 3–4" if r == 3 else f"rank {r}", fontsize=9, color=INK); ax.set_xscale("log"); ax.set_xticks([0.25, 0.5, 1, 2, 4]); ax.set_xticklabels(["¼", "½", "1", "2", "4"]); ax.minorticks_off()
    ax.set_xlabel(r"first zero $\gamma_1$")
axs[0].set_ylabel(r"$\sqrt{2\sum 1/\gamma^2}$")
fig.tight_layout(); fig.savefig("figures/fig3_amplitude.png", dpi=200)
print("ok")
