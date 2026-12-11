"""Exp 690: grade P1-P4 of pred690.txt from the out690_*_ana.txt files. usage: grade690.py"""
import re
def rd(t):
    s = open(f"out690_{t}_ana.txt").read(); z = {k: float(v) for k, v in re.findall(r"^\s+(U|S1|S2|S3|BH)\b.*z\s+([-+.\d]+)$", s, re.M)}
    kh, se = map(float, re.search(r"K_hat = .*? = (\S+) \+- (\S+);", s).groups())
    chi_a = float(re.search(r"a-bins vs BH: (\S+)", s).group(1))
    co = re.search(r"\((\d+) admissible m\).*\(z (\S+)\); chi\^2 (\S+) on", s); return z, kh, se, chi_a, float(co.group(2)), float(co.group(3)) / int(co.group(1))
R = {t: rd(t) for t in ("m2_T1", "m2_T2", "nm1_T1", "nm1_T2", "p1_T2", "p1_T3")}
p1 = [R[t][0]["BH"] for t in ("m2_T1", "m2_T2", "nm1_T1", "nm1_T2")]
print(f"P1: z vs BH {p1} -> {'PASS' if all(abs(x) < 3 for x in p1) else 'FAIL'}")
ok = True
for t in ("m2_T1", "nm1_T1"):
    z, kh, se, ca, cz, cr = R[t]; ok &= ca < 25.2 and abs(cz) < 3 and cr < 1.3
    print(f"P2 {t}: a-bin chi2 {ca}, cofactor z {cz}, chi2/m {cr:.3f}")
print(f"P2: {'PASS' if ok else 'FAIL'}")
c4 = ("nm1_T1", "nm1_T2", "p1_T2", "p1_T3"); s2 = [R[t][0]["S2"] for t in c4]
sg = [(-1 if t.startswith("nm1") else 1) * R[t][0]["S1"] for t in c4]; pooled = sum(sg) / 2
print(f"P3: z vs S2 {s2}; signed z vs S1 {sg}, pooled {pooled:.2f} -> {'PASS' if all(abs(x) < 3 for x in s2) and pooled > 8 else 'FAIL'}")
z, kh, se, *_ = R["m2_T2"]; d0 = (kh - 2.0903) / se; ds = [abs(kh - k) / se for k in (1.6269, 1.8319, 2.3970)]
print(f"P4: K_hat {kh} +- {se}: {d0:+.2f} SE from 2.0903; {', '.join(f'{d:.0f}' for d in ds)} SE from the others -> "
      f"{'PASS' if abs(d0) < 3 and min(ds) > 10 else 'FAIL'}")
