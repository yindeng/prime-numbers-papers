"""Exp 777 grading (fixed before the run).  Uses ana777.main/stats."""
import math, ana777 as A
W = (math.log(1e4), math.log(1e8))
s = A.stats(A.main(*W))
for k, v in s.items(): print(f"{k} {v:.4f}")
print("P1 pooled FVE >= 0.6:", f"{s['fve']:.4f}", "PASS" if s["fve"] >= 0.6 else "FAIL")
print("P2 median corr >= 0.7:", f"{s['med_corr']:.4f}", "PASS" if s["med_corr"] >= 0.7 else "FAIL")
print("P3 corr(Rbar, zeta part) >= 0.7:", f"{s['corr_mean_zeta']:.4f}", "PASS" if s["corr_mean_zeta"] >= 0.7 else "FAIL")
print("P4 FVE drop without zeta >= 0.1:", f"{s['fve'] - s['fve_sym_only']:.4f}", "PASS" if s["fve"] - s["fve_sym_only"] >= 0.1 else "FAIL")
s6 = A.stats(A.main(math.log(1e4), math.log(1e6)))
print("P5 rms(D-Fx) < rms(D-F2) on [1e4,1e6]:", f"{s6['rms_R']:.4f} vs {s6['rms_R2']:.4f}", "PASS" if s6["rms_R"] < s6["rms_R2"] else "FAIL")
for a, b in ((4, 5), (5, 6), (6, 7), (7, 8)):
    q = A.stats(A.main(math.log(10 ** a), math.log(10 ** b)))
    print(f"decade 1e{a}-1e{b}: rms R {q['rms_R']:.4f}  rms R-G {q['rms_RG']:.4f}  FVE {q['fve']:.3f}  median corr {q['med_corr']:.3f}")
