"""Exp 777 post hoc: sizes of the zeta and Sym^2 parts of G over [1e4, 1e8], the first Sym^2 zero, and how much the
zeta part would add if the across-curve mean residual were noise-free.  Usage: post777.py"""
import math, numpy as np, ana777 as A
res = A.main(math.log(1e4), math.log(1e8))
sym = {int(l.split()[0]): float(l.split()[1]) for l in open("sym777.txt")}
print("# N rank gamma1_Sym2 rms(R) rms(G_sym2) rms(G_zeta) corr(R,G)")
for N, v in res.items():
    print(N, v["r"], f"{sym[N]:.3f} {np.sqrt(np.mean(v['R']**2)):.4f} {np.sqrt(np.mean(v['Gs']**2)):.4f} "
          f"{np.sqrt(np.mean(v['Gz']**2)):.4f} {np.corrcoef(v['R'], v['G'])[0,1]:+.3f}")
Rb = np.mean([v["R"] for v in res.values()], 0); Gsb = np.mean([v["Gs"] for v in res.values()], 0); Gz = next(iter(res.values()))["Gz"]
print(f"# mean residual: rms {np.sqrt(np.mean(Rb**2)):.4f}; mean Sym2 part rms {np.sqrt(np.mean(Gsb**2)):.4f}; zeta part rms {np.sqrt(np.mean(Gz**2)):.4f}")
print(f"# corr(Rbar, Gz + mean Gsym2) = {np.corrcoef(Rb, Gz + Gsb)[0,1]:.3f}; corr(Rbar - mean Gsym2, Gz) = {np.corrcoef(Rb - Gsb, Gz)[0,1]:.3f}")
