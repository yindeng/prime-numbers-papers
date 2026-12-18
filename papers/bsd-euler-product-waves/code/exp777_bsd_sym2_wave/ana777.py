"""Exp 777 analysis on exp 776's data (out776.txt, lvals776.txt, zeros776.txt: read as data).
D(t) from lib bsdprod (as exp 776).  Main wave, exact form: Fx(t) = -2 t Re sum_g E1(-i g t)  (E zeros g <= 300).
Residual R = smooth(D) - smooth(Fx)  (Gaussian sigma SIG = 0.1 in t, discrete kernel on the 0.005 grid for both).
Prediction (prime-square tail): G(t) = -t Re[ sum_zeta (E1(a s0) - E1(a t)) - sum_Sym2 (E1(a' s0) - E1(a' t)) ],
a = 1/2 - i gamma, s0 = t/2 (zeta and Sym^2 L(E,s) zeros 0 < gamma <= 80, sym777.txt, zeta777.txt), smoothed the same way.
Asymptotically G ~ -2 e^{-t/4} Re[sum_zeta e^{i g t/2}/(1/2 - i g) - sum_Sym2 ...].
Usage: ana777.py TMIN TMAX   prints per-curve lines and pooled statistics; also the variants used by the predictions."""
import sys, os, math
import numpy as np
from scipy.special import exp1
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib"))
from primelab import bsdprod as B, provenance_line
D776 = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "exp776_bsd_product")
SIG, H = 0.1, 0.005
NMAX = 40000   # amendment in pred777.txt: graded set = curves with N <= 40,000
def Fexact(g, t):
    return -2 * t * np.real(exp1(-1j * np.outer(t, g))).sum(1)
def Gpart(g, t):
    a = 0.5 - 1j * g
    return np.real(exp1(np.outer(t / 2, a)) - exp1(np.outer(t, a))).sum(1)
def main(TMIN, TMAX, out=True):
    data, lv, zs = B.load776(os.path.join(D776, "out776.txt"), os.path.join(D776, "lvals776.txt"), os.path.join(D776, "zeros776.txt"))
    sym = {int(l.split()[0]): np.array([float(x) for x in l.split()[1:]]) for l in open("sym777.txt")}
    zeta = np.array([float(x) for x in open("zeta777.txt").read().split()])
    res = {}
    for N in data:
        if N > NMAX: continue
        if N not in sym: print(f'# no Sym^2 zeros for N = {N} (PARI stack overflow), skipped'); continue
        x, L = data[N]; r, Lr, loc = lv[N]
        t, D = B.scaled_error(x, L, r, Lr, loc)
        Ds, k = B.smooth(D, SIG, H)
        Fxs, _ = B.smooth(Fexact(zs[N], t), SIG, H)
        _, F2s = B.model(zs[N], t, SIG)
        Gz = -t * Gpart(zeta, t); Gs2 = t * Gpart(sym[N], t)
        Gzs, _ = B.smooth(Gz, SIG, H); Gss, _ = B.smooth(Gs2, SIG, H)
        m = (t >= TMIN) & (t <= TMAX); m[:k] = False; m[len(m) - k:] = False
        res[N] = dict(r=r, R=(Ds - Fxs)[m], R2=(Ds - F2s)[m], G=(Gzs + Gss)[m], Gz=Gzs[m], Gs=Gss[m], t=t[m])
    return res
def stats(res):
    ss = lambda v: float((v ** 2).sum())
    SR = sum(ss(v["R"]) for v in res.values()); SG = sum(ss(v["R"] - v["G"]) for v in res.values())
    SS = sum(ss(v["R"] - v["Gs"]) for v in res.values()); SR2 = sum(ss(v["R2"]) for v in res.values())
    cors = sorted(float(np.corrcoef(v["R"], v["G"])[0, 1]) for v in res.values())
    Rbar = np.mean([v["R"] for v in res.values()], 0); Gzb = np.mean([v["Gz"] for v in res.values()], 0)
    return dict(fve=1 - SG / SR, fve_sym_only=1 - SS / SR, med_corr=cors[len(cors) // 2], min_corr=cors[0],
                corr_mean_zeta=float(np.corrcoef(Rbar, Gzb)[0, 1]), rms_R=math.sqrt(SR / sum(len(v["R"]) for v in res.values())),
                rms_R2=math.sqrt(SR2 / sum(len(v["R"]) for v in res.values())),
                rms_RG=math.sqrt(SG / sum(len(v["R"]) for v in res.values())))
if __name__ == "__main__":
    TMIN, TMAX = float(sys.argv[1]), float(sys.argv[2])
    print("# " + provenance_line()); print(f"# window t in [{TMIN}, {TMAX}], sigma {SIG}")
    res = main(TMIN, TMAX)
    print("# N rank rms(R) rms(R-G) corr(R,G) rms(Gzeta) rms(Gsym2)")
    for N, v in res.items():
        print(N, v["r"], f"{np.sqrt(np.mean(v['R']**2)):.4f} {np.sqrt(np.mean((v['R']-v['G'])**2)):.4f} "
              f"{np.corrcoef(v['R'], v['G'])[0,1]:+.4f} {np.sqrt(np.mean(v['Gz']**2)):.4f} {np.sqrt(np.mean(v['Gs']**2)):.4f}")
    for kk, vv in stats(res).items(): print(f"# {kk} {vv:.4f}")
