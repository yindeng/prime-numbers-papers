"""Exp 714 post hoc: (1) zero families forced by a vanishing Hecke multiplier lambda_Q - chi12(Q)(-N/Q) = 0 (e = -1,
Q^2 not dividing N): a(Q^2 N) = 0 mod l for all such N; (2) share of the zeros of a in e = -1 that lie on Q^2-chains
(N' = Q^2 N with a(N) = 0, or a vanishing multiplier), vs. the zero excess over 1/l.  usage: posthoc714.py BINDIR"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hecke714 import legv, chi12, FROZEN
FROZEN = dict(FROZEN); FROZEN[11] = {5: 4, 7: 2, 13: 4, 17: 2, 19: 0, 23: 5}; del FROZEN[23]
bdir = sys.argv[1]
for l in sorted(FROZEN):
    s = np.fromfile(f'{bdir}/spt{l}.bin', np.uint8).astype(np.int64); p = np.fromfile(f'{bdir}/p{l}.bin', np.uint8).astype(np.int64)
    n = np.arange(len(s)); a = (12 * s + ((24 * n - 1) % l) * p) % l; NM = len(s) - 1; N = 24 * n - 1
    e = legv(1 - 24 * n, l); cls = (e == -1) & (n > 0)
    fam = []; expl = np.zeros(len(s), bool)
    for q, lam in FROZEN[l].items():
        for c in (-1, 1):
            if (lam - chi12(q) * c) % l == 0:
                m = np.arange(1, (NM * 24 // (q * q) + 1) // 24 - 1); M = 24 * m - 1
                k = (legv(-M, q) == c) & (M % (q * q) != 0) & (e[m] == -1); m2 = (q * q * M[k] + 1) // 24
                fam.append(f"Q={q} (-N/Q)={c:+d}: {int((a[m2] == 0).sum())}/{len(m2)} zero"); expl[m2] = True
        m = np.arange(1, (NM * 24 // (q * q) + 1) // 24 - 1); M = 24 * m - 1
        # a(N) = 0 forces a(Q^2 N) = 0 only when the third term vanishes: Q^2 does not divide N, or a(N/Q^2) = 0
        third0 = np.ones(len(m), bool); h = M % (q * q) == 0; third0[h] = a[((M[h] // (q * q)) + 1) // 24] == 0
        z = m[(a[m] == 0) & (e[m] == -1) & third0]
        expl[(q * q * (24 * z - 1) + 1) // 24] = True
    zero = cls & (a == 0); tot = cls.sum()
    sq = np.ones(len(s), bool)
    for q in range(5, 200, 2):
        if all(q % r for r in range(3, int(q ** .5) + 1, 2)): sq &= (N % (q * q) != 0)
    sf = cls & sq
    print(f"l={l}: e=-1 n<={NM}: zero share {zero.sum() / tot:.4f} (1/l = {1 / l:.4f}); zeros on Q^2-chains or multiplier families "
          f"{int((zero & expl).sum())}/{int(zero.sum())} (explained cells nonzero: {int((cls & expl & ~zero).sum())}); zero share off them {(zero & ~expl).sum() / (cls & ~expl).sum():.4f}; "
          f"N free of q^2 (5 <= q < 200): {(zero & sf).sum() / sf.sum():.4f}")
    for f in fam: print("   multiplier-zero family", f)
