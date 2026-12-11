"""Exp 311 post hoc: how the two-point sums of a scale with N.  S_h(N) = sum_{n<=N} a(n)a(n+h); compare |S_h(N)| with sqrt(N) and N^{1/4}
over N = 2^17..2^23 (fitted exponent of the rms over h = 1..20), and the same for lambda.  Also the one-point envelope exponent at the same N.
Usage: python3 posthoc311.py > posthoc311_out.txt"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
print(provenance_line())
a = np.fromfile('a311.bin', dtype=np.float64); N = len(a); A = np.concatenate([[0.0], a])
Om = np.zeros(N + 1, dtype=np.int16); rem = np.arange(N + 1)
spf = np.zeros(N + 1, dtype=np.int64)
for p in range(2, int(N ** 0.5) + 1):
    if spf[p] == 0: s = spf[p * p::p]; s[s == 0] = p; spf[p * p::p] = s
i = np.arange(N + 1); spf[(spf == 0) & (i >= 2)] = i[(spf == 0) & (i >= 2)]
while True:
    m = rem > 1
    if not m.any(): break
    Om[m] += 1; rem[m] //= spf[rem[m]]
lam = np.where(Om % 2 == 0, 1.0, -1.0); lam[0] = 0
Ns = [2 ** k for k in range(17, 23)] + [N - 21]
for name, f in (('a', A), ('lambda', lam)):
    rows = []
    for n in Ns:
        S = np.array([np.dot(f[1:n + 1], f[1 + h:n + 1 + h]) for h in range(1, 21)]); rows.append(math.sqrt(np.mean(S ** 2)))
    ex = np.polyfit(np.log(Ns), np.log(rows), 1)[0]
    print(f"{name}: rms_h |S_h(N)| at N = 2^17..2^23: {' '.join(f'{r:.1f}' for r in rows)};  /sqrt N: {' '.join(f'{r / math.sqrt(n):.3f}' for r, n in zip(rows, Ns))};  fitted exponent {ex:.3f}")
