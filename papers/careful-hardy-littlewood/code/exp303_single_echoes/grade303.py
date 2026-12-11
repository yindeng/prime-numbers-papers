"""Exp 303: grade pred303.txt from predict303.txt and measure303.txt.  Usage: python3 grade303.py > grade303_out.txt"""
import math
import numpy as np
P = lambda ok: 'PASS' if ok else 'FAIL'
pred = {}
for l in open('predict303.txt'):
    if l.startswith('W '):
        j, a, N, Pp, D = map(int, l.split()[1:]); pred[(j, a)] = (N, Pp, D)
meas = {}; cur = None
for l in open('measure303.txt'):
    if l.startswith('# echo302 measure'):
        t = l.split(); f = int(t[3].split('=')[1]); X1 = int(t[4].split('=')[1]); cur = (f, X1.bit_length() - 1)
    elif l.startswith('S ') and cur:
        a, N, S = map(int, l.split()[1:]); meas[(cur[0], cur[1], a)] = (N, S)
cells = [(j, a) for j in range(10, 30) for a in range(1, 9)]
D = np.array([pred[c][2] for c in cells], float); V = np.array([pred[c][0] + 2 * pred[c][1] for c in cells], float)
Nn = np.array([pred[c][0] for c in cells], float)
assert all(meas[(2, j, a)][0] == pred[(j, a)][0] for j, a in cells)
S = np.array([meas[(2, j, a)][1] for j, a in cells], float); Sc = np.array([meas[(3, j, a)][1] for j, a in cells], float)
norm = math.sqrt(np.sum(D ** 2 / V)); Z = np.sum(D * S / V) / norm
print(f"Z0 (predicted) = {norm:.3f}")
print(f"P1 matched filter Z = {Z:.3f} (>= 1.5 and |Z - {norm:.2f}| <= 2) -> {P(Z >= 1.5 and abs(Z - norm) <= 2)}")
T = np.sum((S - D) ** 2 / V); print(f"P2 residual T = {T:.1f} in [121.3, 204.5] (160 cells) -> {P(121.3 <= T <= 204.5)}")
Zc = np.sum(D * Sc / Nn) / math.sqrt(np.sum(D ** 2 / Nn)); Tc = np.sum(Sc ** 2 / Nn)
print(f"P3 control n^2+1: Z_ctrl = {Zc:.3f} (|.| <= 2.5); T_ctrl = {Tc:.1f} in [121.3, 204.5] -> {P(abs(Zc) <= 2.5 and 121.3 <= Tc <= 204.5)}")
ev = np.array([a % 2 == 0 for j, a in cells]); r = np.corrcoef(S[ev] / np.sqrt(V[ev]), D[ev] / np.sqrt(V[ev]))[0, 1]
print(f"P4 correlation over the 80 even cells of S/sqrt(V) with D/sqrt(V): {r:+.3f} (> 0) -> {P(r > 0)}")
Tn = np.sum(S ** 2 / V); print(f"(for comparison: T without the echo term sum S^2/V = {Tn:.1f}; T - T_no-echo = {T - Tn:+.1f})")
print("per class, pooled over windows: sum D, sum S, sqrt(sum V)")
for a in range(1, 9):
    m = np.array([c[1] == a for c in cells]); print(f"  a={a}: D {D[m].sum():+8.0f}  S {S[m].sum():+8.0f}  sd {math.sqrt(V[m].sum()):7.0f}")
