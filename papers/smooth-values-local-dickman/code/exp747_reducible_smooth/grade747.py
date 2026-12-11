"""Exp 747: grade pred747.txt (n^2-1 = (n-1)(n+1)). Inputs (this directory): out746.txt (ps746 counts), model747_g0.005.txt (prediction, grid
0.005), model747_g0.0025.txt (grid check). sigma^2 = binomial^2 + (grid spread)^2. Run: python3 grade747.py > grade747.txt"""
import math
L = open('out747.txt').read().split('\n'); N = int(L[0].split()[-2])
D = {l.split()[0]: list(map(int, l.split()[2:])) for l in L[1:] if l.strip()}
def load(f): return {f'{float(l.split()[0]):g}': list(map(float, l.split()[1:])) for l in open(f)}
M, M2 = load('model747_g0.005.txt'), load('model747_g0.0025.txt')
print(f'n values {N}')
zj, zr, closer = [], [], 0
for a in sorted(D, key=float):
    J, m0, m1 = D[a]; y, mj, mm, mr, _, _ = M[f'{float(a):g}']; gj, gr = abs(mj - M2[f'{float(a):g}'][1]), abs(mr - M2[f'{float(a):g}'][3])
    pj = J / N; sj = math.sqrt(mj * (1 - mj) / N); z = (pj - mj) / math.hypot(sj, gj); zj.append(z)
    Ro = J * N / (m0 * m1); sR = Ro * math.sqrt((1 - pj) / J); w = (Ro - mr) / math.hypot(sR, gr); zr.append(w)
    closer += abs(Ro - mr) < abs(Ro - 1)
    print(f'a {a}: y {y:.6g} | joint obs {J} ({pj:.6e}) model {mj:.6e} grid {gj:.1e} z {z:+.2f} | R obs {Ro:.5f} model {mr:.5f} z {w:+.2f} | marginal obs {m0 / N:.6f} model {mm:.6f}')
pf = lambda b: 'PASS' if b else 'FAIL'
print(f'P1: joint shares, max |z| {max(map(abs, zj)):.2f} ->', pf(max(map(abs, zj)) <= 3))
print(f'P2: correlation ratio R, max |z| {max(map(abs, zr)):.2f} ->', pf(max(map(abs, zr)) <= 3))
print(f'P3: model R closer than independence (R = 1) in {closer}/{len(D)} cells ->', pf(closer == len(D)))
