"""Exp 776 grading (fixed before the registered run).  Usage: grade776.py RAW   (RAW from runall776.sh 1e8)
Fresh window W = [ln 1e6, ln 1e8]; reference window W0 = [ln 1e4, ln 1e6]; smoothing SIG = 0.05."""
import subprocess, sys, math
raw = sys.argv[1]
def run(a, b):
    out = subprocess.run([sys.executable, "ana776.py", raw, str(a), str(b), "0.05"], capture_output=True, text=True, check=True).stdout
    rows = []
    for l in out.splitlines():
        if l.startswith("#"): continue
        f = l.replace("|", "").split()
        rows.append(dict(N=int(f[0]), r=int(f[1]), lnR=float(f[2]), lnR0=float(f[3]), mDF2=float(f[6]), rawF2=float(f[10]),
                         tr=float(f[11]), sD=float(f[12]), sF2=float(f[14]), corr=float(f[15])))
    return out, rows
out, R = run(math.log(1e6), math.log(1e8)); _, R0 = run(math.log(1e4), math.log(1e6))
print(out)
n = len(R)
m = sum(x["mDF2"] for x in R) / n; mx = max(abs(x["mDF2"]) for x in R)
print(f"P1 pooled mean(D-F2) = {m:+.4f} (|.| <= 0.10), max |mean(D-F2)| = {mx:.3f} (<= 0.35):", "PASS" if abs(m) <= 0.10 and mx <= 0.35 else "FAIL")
c = sum(x["corr"] >= 0.99 for x in R); fve = 1 - sum(x["sF2"] ** 2 for x in R) / sum(x["sD"] ** 2 for x in R)
print(f"P2 smoothed corr >= 0.99 in {c}/{n} (>= 45), pooled FVE = {fve:.4f} (>= 0.98):", "PASS" if c >= 45 and fve >= 0.98 else "FAIL")
k = sum(x["rawF2"] <= 2 * x["tr"] for x in R)
print(f"P3 raw rms(D-F2) <= 2 x truncation noise in {k}/{n} (>= 44):", "PASS" if k >= 44 else "FAIL")
a = math.sqrt(sum(x["sF2"] ** 2 for x in R) / n); b = math.sqrt(sum(x["sF2"] ** 2 for x in R0) / n)
print(f"P4 pooled smoothed residual rms: fresh {a:.4f} vs reference {b:.4f}, ratio {a / b:.3f} (<= 0.67):", "PASS" if a / b <= 0.67 else "FAIL")
w = sum(abs(x["lnR"]) < abs(x["lnR0"]) for x in R)
print(f"P5 at x = 1e8, |log ratio| with sqrt2 smaller than without in {w}/{n} (= {n}):", "PASS" if w == n else "FAIL")
