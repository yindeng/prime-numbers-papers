"""Exp 776 post hoc: pooled smoothed residual rms(Ds - F2s) per decade of x (sigma 0.05), all curves of RAW,
against the scale t * x^(-1/4) expected from the prime-square (Sym^2 and zeta) fluctuation.  Usage: resid776.py RAW"""
import subprocess, sys, math
raw = sys.argv[1]
print("# decade  pooled_smoothed_resid  pooled_raw_resid  t_mid*x_mid^(-1/4)")
for k in range(4, 8):
    a, b = math.log(10 ** k), math.log(10 ** (k + 1))
    out = subprocess.run([sys.executable, "ana776.py", raw, str(a), str(b), "0.05"], capture_output=True, text=True).stdout
    rows = [l.replace("|", "").split() for l in out.splitlines() if not l.startswith("#")]
    s = math.sqrt(sum(float(f[14]) ** 2 for f in rows) / len(rows)); r = math.sqrt(sum(float(f[10]) ** 2 for f in rows) / len(rows))
    tm = (a + b) / 2
    print(f"1e{k}-1e{k+1} {s:.4f} {r:.4f} {tm * math.exp(-tm / 4):.4f}")
