"""Exp 235: grade P1-P4 (pred235.txt) from data235_h*.txt.  usage: python3 grade235.py > grade235.txt"""
import math
import numpy as np
exec(open('values235.py').read().split('data = len')[0])
C2 = 0.66016181584686957; S1, A = 0.375065, 0.533822; V, AV = 0.307705, 1.44763
res = {}
for h in HS:
    mod = load(f'model235_h{h}.txt'); dat = load(f'data235_h{h}.txt')
    M, Mw, B, Bw = mod[0], mod[1], mod[2], mod[3]; P, Pw = dat[4], dat[5]
    Lx = h * math.log(10); T = np.convolve(B, t)[:K]
    out = []
    z = [(P[k] - M[k]) / math.sqrt(M[k]) for k in range(K) if M[k] >= 100]
    zw = [(Pw[k] - Mw[k]) / math.sqrt(Mw[k]) for k in range(K) if Mw[k] >= 100]
    p1 = all(abs(v) <= 4 for v in z + zw)
    out.append(f'P1 {"pass" if p1 else "FAIL"}: {len(z)}+{len(zw)} cells, max|z| {max(map(abs, z + zw)):.2f}, chi2/n {np.mean(np.square(z + zw)):.2f}')
    mP, vP, skP = moments(P); mB, vB, _ = moments(B)
    dm, dv = mP - mB, vP - vB; pm, pv = S1 - A / Lx, V - AV / Lx
    p2 = abs(dm - pm) <= 0.0015 and abs(dv - pv) <= 0.006
    out.append(f'P2 {"pass" if p2 else "FAIL"}: mean shift {dm:.5f} vs {pm:.5f} (diff {dm-pm:+.5f}); var shift {dv:.4f} vs {pv:.4f} (diff {dv-pv:+.4f})')
    r1 = P[1] / B[1]; R = P[12:15].sum() / B[12:15].sum(); Rm = M[12:15].sum() / B[12:15].sum(); s = R / math.sqrt(P[12:15].sum())
    p3 = abs(r1 - C2) <= 0.003 and abs(R - Rm) <= 3 * s + 0.01 and (RINF - R) > 3 * s
    out.append(f'P3 {"pass" if p3 else "FAIL"}: R1 {r1:.5f}; pooled R12-14 {R:.4f} +- {s:.4f} (model {Rm:.4f}; R_inf - R = {(RINF-R)/s:.1f} sigma)')
    bulk = [T[k] / P[k] - 1 for k in range(1, 6)]; ov = T[8] / P[8] - 1
    pre = {12: 0.063, 14: 0.048, 16: 0.037, 18: 0.030}[h]
    p4 = max(map(abs, bulk)) <= 0.015 and abs(ov - pre) <= 0.01
    out.append(f'P4 {"pass" if p4 else "FAIL"}: bulk max |T~/P-1| {max(map(abs, bulk)):.4f}; k=8 overshoot {ov:+.4f} (registered {pre:+.3f})')
    out.append(f'   data: mean {mP:.5f} var {vP:.5f} skew {skP:+.4f}; primes {P.sum():.0f}')
    print(f'## 1e{h}'); print('\n'.join(out))
