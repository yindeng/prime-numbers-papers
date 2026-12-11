"""Exp 694: grade P1-P4 of pred694.txt from out694_*_ana.txt. usage: python3 grade694.py > grade694.txt"""
import re
F = ["2_0_1", "1_0_5", "2_2_3", "3_0_1"]; R = {}
for f in F:
    for T in ("T1", "T2"):
        s = open(f"out694_{f}_{T}_ana.txt").read(); d = {}
        for name in ("S1 (K)", "BH", "S2c", "BHc"):
            d[name] = float(re.search(r"^  " + re.escape(name) + r"\s+\d+ \(\S+\)\s+z\s+(\S+)", s, re.M).group(1))
        d["chiC"] = float(re.search(r"vs BHc: (\S+)", s).group(1))
        m = re.search(r"\((\d+) admissible m\): observed \d+, BH \d+ \(z (\S+)\); chi\^2 (\S+) on", s)
        d["nm"], d["cz"], d["cchi"] = int(m.group(1)), float(m.group(2)), float(m.group(3)); R[f, T] = d
cells = [(f, T) for f in F for T in ("T1", "T2")]
p1 = [R[c]["BHc"] for c in cells]
print("P1 |z| vs BHc < 3, eight cells:", " ".join(f"{z:+.2f}" for z in p1), "PASS" if all(abs(z) < 3 for z in p1) else "FAIL")
p2 = [R[c]["BH"] for c in cells if c[0] != "1_0_5"]
print("P2 z vs BH < -10, six non-monic cells:", " ".join(f"{z:+.2f}" for z in p2), "PASS" if all(z < -10 for z in p2) else "FAIL")
ok = True; out = []
for f in F:
    d = R[f, "T1"]; o = d["chiC"] < 25.2 and abs(d["cz"]) < 3 and d["cchi"] / d["nm"] < 1.3; ok &= o
    out.append(f"{f}: chi2 {d['chiC']:.1f}, cofactor z {d['cz']:+.2f}, chi2/m {d['cchi'] / d['nm']:.2f}")
print("P3 T1 a-bins and cofactors:", "; ".join(out), "PASS" if ok else "FAIL")
a = [R["1_0_5", T]["S2c"] for T in ("T1", "T2")]; b = [R["1_0_5", T]["S1 (K)"] for T in ("T1", "T2")]
print("P4 n^2+5: z vs S2c", " ".join(f"{z:+.2f}" for z in a), "; z vs S1", " ".join(f"{z:+.2f}" for z in b),
      "PASS" if all(abs(z) < 3 for z in a) and all(z > 8 for z in b) else "FAIL")
