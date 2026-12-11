"""Exp 633 grade.  Usage: grade633.py out.txt   (histograms over n in (N0, N]; registered N0 = 1e7, N = 2.5e7)
Classes e = ((1 - 24n)/l): -1 (NR), +1 (QR), 0 (the Ramanujan/Serre progression 24n = 1 mod l).
s = (zero share) * l; z = (zeros - n/l) / sqrt(n (1/l)(1 - 1/l)).
P1 NR-class zero share for l = 5, 7, 13: s in [1.045, 1.065], [1.115, 1.135], [1.050, 1.070].
P2 zero share is 1/l (|z| <= 3.5) in the QR class for l = 5, 7, 11, 13, 17, 19, 23, 29 and in the NR class for
   l = 11, 17, 19, 23, 29 (13 tests).
P3 Serre progression, l = 13, 17, 19, 23, 29: zero excess z > 3 each; for l = 13, s in [1.04, 1.14].
P4 nonzero residues uniform inside the NR class for l = 5, 7, 13 (chi^2 over the l - 1 nonzero residues, |z| <= 3)."""
import sys, math
H = {}
for line in open(sys.argv[1]):
    a = line.split()
    if a[0] == 'H': H[(int(a[1]), int(a[2]))] = list(map(int, a[3:]))
def zs(l, e):
    h = H[(l, e)]; n = sum(h); z0 = h[0]; return z0 * l / n, (z0 - n / l) / math.sqrt(n * (1 / l) * (1 - 1 / l)), n
f = lambda b: "PASS" if b else "FAIL"
for l in sorted({k[0] for k in H}):
    print(f"l {l}: " + "; ".join(f"class {e:+d}: n {zs(l,e)[2]}, s {zs(l,e)[0]:.4f}, z {zs(l,e)[1]:+.2f}" for e in (-1, 1, 0)))
band = {5: (1.045, 1.065), 7: (1.115, 1.135), 13: (1.050, 1.070)}
r1 = {l: zs(l, -1)[0] for l in band}
print("P1 NR-class s:", " ".join(f"l={l}: {r1[l]:.4f} {band[l]}" for l in band), "->", f(all(band[l][0] <= r1[l] <= band[l][1] for l in band)))
t2 = [(l, 1, zs(l, 1)[1]) for l in (5, 7, 11, 13, 17, 19, 23, 29)] + [(l, -1, zs(l, -1)[1]) for l in (11, 17, 19, 23, 29)]
print("P2 uniform zero share (z):", " ".join(f"{l}{'+' if e > 0 else '-'}:{z:+.2f}" for l, e, z in t2), "->", f(all(abs(z) <= 3.5 for _, _, z in t2)))
t3 = {l: zs(l, 0) for l in (13, 17, 19, 23, 29)}
print("P3 Serre progression:", " ".join(f"l={l}: s {v[0]:.4f} z {v[1]:+.2f}" for l, v in t3.items()), "->",
      f(all(v[1] > 3 for v in t3.values()) and 1.04 <= t3[13][0] <= 1.14))
t4 = {}
for l in (5, 7, 13):
    h = H[(l, -1)][1:]; n = sum(h); e = n / (l - 1); chi = sum((x - e) ** 2 / e for x in h); df = l - 2; t4[l] = (chi - df) / math.sqrt(2 * df)
print("P4 nonzero residues uniform in NR class (z):", " ".join(f"l={l}: {z:+.2f}" for l, z in t4.items()), "->", f(all(abs(z) <= 3 for z in t4.values())))
