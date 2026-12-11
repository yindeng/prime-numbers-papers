"""Exp 227: the first-order (in the window's count error E) part of the lag-level and near terms, derived, against the
41 measured N of corr227_out_9N.txt and corr227_out.txt.
Far window (delta = Lambda - mu_z, X odd slots, count error E): by the modulus identity lag = 4(C2-1)T_1 + 4C2 sum_{d>1} f(d)T_d,
T_d = 1/2[sum_r E_r^2 - V_HL^(d)]. For d = m p (m | P(z) squarefree, p > z prime) the class 0 mod p carries the deterministic
mass -2X/(p phi(m)) per coprime class c mod m while the primes' excess E_c sits in the p-1 nonzero classes, so
sum_r E_r^2 has the first-order part 2 E (2X/(p phi(m)))/(p-1) summed over c, i.e. T_{mp}^(1) = 2 X E/(p (p-1) phi(m));
for two large primes p, q: T_{mpq}^(1) ~ 2 X E (1/p + 1/q)/((p-1)(q-1) phi(m)). The E^2 parts cancel between moduli
(sum_d f(d)/d = 1/C2), which is the exact shift invariance. Hence
  lag^(1) = 4 C2 Pi_z 2 X E [ sum_{p>z} 1/((p-2) p (p-1)) + sum_{p<q, >z} (1/p + 1/q)/((p-2)(q-2)(p-1)(q-1)) ],
  Pi_z = sum_{m | P(z)} f(m)/phi(m) = prod_{3<=l<=z} (1 + 1/((l-1)(l-2))).
Near window (raw Lambda, X_n odd slots, mean 2 per odd slot, count error E_n): near = sum_d w_d U_d with
w_d = 4 f(d)[C2 - C_z 1_{d|P(z)}], U_d^(1) = 2 X_n E_n/phi(d), so near^(1) = 8 X_n E_n [C2 Pi_all - C_z Pi_z],
Pi_all = prod_{p odd} (1 + 1/((p-1)(p-2))), C_z = prod_{3<=l<=z}(1 - 1/(l-1)^2); C2 Pi_all - C_z Pi_z = C_z Pi_z [prod_{p>z}(1 + 1/(p-1)^3) - 1].
Units: D4 per N, x(-2/diag_N). Usage: python3 derive227.py -> derive227_out.txt"""
import os, sys, math, re
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.sieve import primes_upto
Z = 13; P = primes_upto(10 ** 7)[1:].astype(float); small = P[P <= Z]; big = P[P > Z]
C2 = float(np.exp(np.log1p(-1.0 / (P - 1) ** 2).sum())); Cz = float(np.prod(1 - 1.0 / (small - 1) ** 2))
Piz = float(np.prod(1 + 1.0 / ((small - 1) * (small - 2))))
s1 = float((1.0 / ((big - 2) * big * (big - 1))).sum())
# pair sum over p < q, both > z: sum (1/p + 1/q)/((p-2)(q-2)(p-1)(q-1)) = A B - (diagonal), with A = sum 1/(p(p-1)(p-2)), B = sum 1/((p-1)(p-2))
A = s1; B = float((1.0 / ((big - 1) * (big - 2))).sum()); diag = float((1.0 / (big * (big - 1) ** 2 * (big - 2) ** 2)).sum())
s2 = A * B - diag                      # sum over ordered pairs p != q of (1/p)/(...)(...) = sum_{p<q} (1/p + 1/q)/(...)
Kfar = 4 * C2 * Piz * 2 * (s1 + s2)
Knear = 8 * Cz * Piz * float(np.expm1(np.log1p(1.0 / (big - 1) ** 3).sum()))
out = [provenance_line(), f'C2 {C2:.6f}, C_z {Cz:.6f}, Pi_z {Piz:.6f}; far: sum_p {s1:.3e}, pairs {s2:.3e}, K_far {Kfar:.4e}; near: K_near {Knear:.4e}  (raw: term = K X E)']
rows = []
for f in ('corr227_out_9N.txt', 'corr227_out.txt'):
    for line in open(os.path.join(HERE, f)):
        m = re.match(r'N=(\d+): far ([-+\d.]+), 4T1 ([-+\d.]+), lag ([-+\d.]+), near ([-+\d.]+), E_far ([-+\d.]+), E_near ([-+\d.]+)', line)
        if m: rows.append([float(v) for v in m.groups()])
a = np.array(rows); N = a[:, 0]; lag = a[:, 3]; near = a[:, 4]; ef = a[:, 5]; en = a[:, 6]
dN = N * (np.log(N) ** 2 - 2 * np.log(N) + 2 - math.pi ** 2 / 6); X = N / 4; s = np.sqrt(N / 2)
lag1 = -2 / dN * Kfar * X * ef * s; near1 = -2 / dN * Knear * X * en * s
out.append(f'{len(rows)} N. Predicted slope per unit E/sqrt(N/2) at N = 2e6, 6e6, 2e7: ' + ', '.join(f'{-2 / (n * (math.log(n) ** 2 - 2 * math.log(n) + 2 - math.pi ** 2 / 6)) * Kfar * n / 4 * math.sqrt(n / 2):+.4f}' for n in (2e6, 6e6, 2e7)) + ' (far); near x ' + f'{Knear / Kfar:.3f}')
for name, y, y1 in (('lag', lag, lag1), ('near', near, near1)):
    sl, ic = np.polyfit(y1, y, 1); res = y - y1; r = np.corrcoef(y, y1)[0, 1]
    out.append(f'  {name}: measured = {sl:+.3f} x derived {ic:+.4f} (r = {r:+.3f}); measured - derived: mean {res.mean():+.4f}, sd {res.std(ddof=1):.4f} (sd of measured {y.std(ddof=1):.4f}, of derived {y1.std(ddof=1):.4f})')
out.append('  N | lag measured | derived | near measured | derived')
for i in np.argsort(N): out.append(f'  {int(N[i]):>9d} | {lag[i]:+.5f} | {lag1[i]:+.5f} | {near[i]:+.5f} | {near1[i]:+.5f}')
txt = '\n'.join(out); print('\n'.join(out[:4])); open(os.path.join(HERE, 'derive227_out.txt'), 'w').write(txt + '\n')
