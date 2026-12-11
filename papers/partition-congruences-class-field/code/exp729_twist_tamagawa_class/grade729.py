"""Exp 729 grading of ana729_37a.txt and ana729_66a.txt against pred729.txt."""
def read(fn):
    C, P, H = {}, {}, {}
    for l in open(fn):
        t = l.split()
        if not t or t[0] == '#': continue
        if t[0] == 'K': P[int(t[1])] = (int(t[2]), float(t[3]), float(t[4]))
        elif t[0] == 'H': H[int(t[1])] = (float(t[-2]), float(t[-1]))
        else: C[(int(t[0]), int(t[1]))] = (int(t[2]), int(t[3]))
    return C, P, H
C37, P37, H37 = read('ana729_37a.txt'); C66, P66, H66 = read('ana729_66a.txt')
z0 = sum(z for (K, w), (c, z) in C37.items() if K == 0)
print('P1 37a zeros at K = 0:', z0, 'PASS' if z0 == 0 else 'FAIL')
m37 = [P37[k][2] for k in (0, 2, 4)]; m66 = [P66[k][2] for k in (1, 3, 5)]
print('P2 mean log2 x 37a', m37, '66a', m66, 'PASS' if m37[0] < m37[1] < m37[2] and m66[0] < m66[1] < m66[2] else 'FAIL')
ok = H37[2][0] > 0.01 and H37[2][1] < 0.35 and H66[3][0] > 0.01 and H66[3][1] < 0.35
print('P3 37a K=2 (p, spread)', H37[2], '66a K=3', H66[3], 'PASS' if ok else 'FAIL')
z = [P37[k][1] for k in (0, 2, 4)]
print('P4 37a zero share', z, 'PASS' if z[0] < z[1] < z[2] else 'FAIL')
