"""Exp 639 grade (pred639.txt).  Usage: grade639.py out.txt   (p in [1e7, 1e8): quarter decades 28..31)"""
import sys, subprocess, math
out = subprocess.run([sys.executable, 'ana639.py', sys.argv[1], '28', '32'], capture_output=True, text=True).stdout; print(out)
L = out.split('\n'); lam = math.pi ** 2 / (12 * math.log(2))
diff = float(L[1].split('diff ')[1].split(')')[0]); vz = float(L[2].split('  = ')[1].split(' sigma')[0]); mz = float(L[2].split('mean Z ')[1].split(',')[0])
rel = {}; 
for l in L:
    if l.strip().startswith('a ='): k = int(l.split('=')[1].split(':')[0]); rel[k] = float(l.split('rel ')[1].split()[0])
    if l.strip().startswith('a > 50'): big = float(l.split('rel ')[1])
g = lambda b: "PASS" if b else "FAIL"
print("P1 Levy excess sum log eps / sum l - lambda in [0, +0.0006]:", f"{diff:+.6f} ->", g(0 <= diff <= 0.0006))
print("P2 Var Z / sigma^2 in [0.95, 1.05] (no palindromic doubling):", f"{vz:.3f} ->", g(0.95 <= vz <= 1.05))
print("P3 mean Z in [+0.05, +0.15]:", f"{mz:+.4f} ->", g(0.05 <= mz <= 0.15))
ok4 = all(abs(rel[k]) <= 0.001 for k in (1, 2, 3, 4, 5, 10)) and -0.02 <= big <= -0.005
print("P4 Gauss–Kuzmin: a = 1..5, 10 within 0.1% relative; a > 50 deficit in [-2%, -0.5%]:", g(ok4))
