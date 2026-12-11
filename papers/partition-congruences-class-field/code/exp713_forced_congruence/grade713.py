"""Exp 713: grade pred713.txt from out713_A.txt (fresh range, l = 17 ... 31) and out713_B.txt (l = 11, n <= 2.2e7)."""
def rd(f):
    d = {}
    for l in open(f):
        t = l.split()
        if t and t[0].startswith('l=') and t[2] == 'count':
            c = int(t[3]); d[(int(t[0][2:]), t[1])] = (c, int(t[5]) if c else 0)
    return d
A, B = rd('out713_A.txt'), rd('out713_B.txt')
c1 = [(l,) + A[(l, 'forced')] for l in (17, 19, 23)]
p1 = all(c == a for _, c, a in c1) and sum(c for _, c, _ in c1) >= 200
print("P1 forced e=-1, relation A, l = 17, 19, 23, n in (1.6e7, 2.2e7]: " + ", ".join(f"l={l} {a}/{c}" for l, c, a in c1) + f": {'PASS' if p1 else 'FAIL'}")
c2 = [(l,) + A[(l, 'forced')] for l in (29, 31)]
p2 = all(c < 10 or a / c < 0.5 for _, c, a in c2)
print("P2 forced e=-1, relation A, l = 29, 31: " + ", ".join(f"l={l} {a}/{c}" for l, c, a in c2) + f": {'PASS' if p2 else 'FAIL'}")
c3 = [A[(l, 'free')] for l in (17, 19, 23)]; s3 = sum(a for _, a in c3) / sum(c for c, _ in c3)
p3 = s3 < 0.15
print(f"P3 free e=-1, relation A pooled share, l = 17, 19, 23: {s3:.4f} (< 0.15): {'PASS' if p3 else 'FAIL'}")
c4, a4 = B[(11, 'forced')]
p4 = c4 >= 50 and a4 == c4
print(f"P4 l = 11 forced e=-1, n <= 2.2e7, relation A: {a4}/{c4}: {'PASS' if p4 else 'FAIL'}")
