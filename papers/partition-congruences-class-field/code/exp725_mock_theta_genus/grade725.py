"""Grade exp 725. usage: python3 grade725.py share725.txt z725.txt"""
import sys, numpy as np
D = {int(l.split()[0]): float(l.split()[-1]) for l in open(sys.argv[1]) if l[0].isdigit()}
Z = {int(l.split()[0]): (float(l.split()[7]), float(l.split()[8])) for l in open(sys.argv[2]) if l[0].isdigit()}
Q = sorted(set(D) & set(Z))
print('# q delta diff se agree')
for q in Q: print(q, f'{D[q]:+.3f}', f'{Z[q][0]:+.4f}', f'{Z[q][1]:.4f}', np.sign(D[q]) == np.sign(Z[q][0]))
big = [q for q in Q if abs(D[q]) >= 0.2]; ag = sum(np.sign(D[q]) == np.sign(Z[q][0]) for q in big)
print(f'P1: {"PASS" if ag >= 0.9 * len(big) and big else "FAIL"}  {ag}/{len(big)} agree')
r = np.corrcoef([D[q] for q in Q], [Z[q][0] for q in Q])[0, 1]
print(f'P2: {"PASS" if r >= 0.8 else "FAIL"}  r = {r:.3f} over {len(Q)} q')
small = [q for q in Q if abs(D[q]) < 0.05]; ok = sum(abs(Z[q][0]) < 0.05 for q in small)
print(f'P3: {"PASS" if small and ok >= 0.8 * len(small) else "FAIL"}  {ok}/{len(small)} with |diff| < 0.05')
x = np.array([D[q] for q in Q]); y = np.array([Z[q][0] for q in Q]); print(f'slope (diff on delta, through 0): {np.dot(x, y) / np.dot(x, x):.3f}')
