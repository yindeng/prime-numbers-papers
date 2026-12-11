"""Exp 124 second round: Q1-Q4 of pred124b.txt at 1e14 and 1e16.  usage: python3 ana124c.py hist_dir"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from ana124 import load, sums, B, HS, K
from ana124b import run
from corr124 import corrected

print(provenance_line())
res = run(sys.argv[1], ['1e14', '1e16'])
ok = {'Q1': res['1e14'][0] <= 1.5e-3 and res['1e16'][0] <= 1.2e-3 and res['1e16'][1] < 1.13e-4,
      'Q3': res['1e14'][4] <= 1 and res['1e16'][4] <= 1}
ang = [np.pi / 4, -np.pi / 4, np.pi / 2, -np.pi / 2]
q2, q4 = True, True
for t in ['1e14', '1e16']:
    T = load(sys.argv[1], t); L = np.log(float(t) + B / 2); ex, sig = [], []
    for k, h in enumerate(HS):
        N = T[:, k].sum(0)
        for a in ang:
            for b in ang:
                z, w = np.exp(1j * a), np.exp(1j * b)
                A, Bw, P = sums(N, z, w); pp = corrected(z, w, h, L) * A * Bw / B
                s = np.sqrt(B) / abs(pp); d = abs(P / pp - 1)
                ex.append((d - 4 * s) * L * L); sig.append(abs(P - pp) / np.sqrt(B))
        for z in [0.5, 1, 1.5, 1j, -1]:
            wz = abs(z) ** (2 * np.arange(K))
            sub = [abs(sums(T[s, k], z, -1)[2]) / np.sqrt(T[s, k].sum(1) @ wz) for s in range(T.shape[0])]
            rms = np.sqrt(np.mean(np.square(sub)))
            full = abs(sums(N, z, -1)[2]) / np.sqrt(N.sum(1) @ wz)
            q4 &= 0.3 <= rms <= 3 and full < 30
    rr = np.sqrt(np.mean(np.square(sig)))
    print(f'{t}: Q2 max (|d|-4sigma)L^2 = {max(ex):.2f} (limit 20); rms |P-pred|/sqrt(B) = {rr:.2f}')
    q2 &= max(ex) <= 20
    if t == '1e16':
        q2 &= rr <= 2.7
ok['Q2'], ok['Q4'] = q2, q4
print('verdicts:', ok)
