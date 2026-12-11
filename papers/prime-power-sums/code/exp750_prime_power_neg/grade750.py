"""Exp 750 grading of P1-P3 on the 1e9 run (out750.txt). Usage: python3 grade750.py out750.txt"""
import sys, math
KS = [-0.25, -0.40, -0.60, -0.75, -0.90]
path = sys.argv[1] if len(sys.argv) > 1 else "out750.txt"
rows = []; posm = {}
for l in open(path):
    t = l.split()
    if l.startswith('x ') and len(t) >= 2 + len(KS):
        rows.append((float(t[1]), [float(v) for v in t[2:2 + len(KS)]]))
    elif l.startswith('posmeasure'):
        k = float(t[1].split('=')[1]); posm[k] = {int(p.split(':')[0]): float(p.split(':')[1]) for p in t[2:]}

def raw_at(xt, j):
    x, E = min(rows, key=lambda r: abs(r[0] - xt))
    return E[j] * x ** (KS[j] + 0.5) / math.log(x), x

print(f"# raw offset pi_k - li(x^(k+1)) at x~1e6 and x~1e9:")
print(f"# {'k':>6} {'off@1e6':>12} {'off@1e9':>12} {'|diff|':>10} {'ratio':>8}")
off = {}
for j, k in enumerate(KS):
    o6, x6 = raw_at(1e6, j); o9, x9 = raw_at(1e9, j); off[k] = (o6, o9)
    print(f"  {k:+.2f} {o6:>12.4f} {o9:>12.4f} {abs(o9-o6):>10.4f} {(abs(o9)/max(abs(o6),1e-9)):>8.2f}")

ln10 = math.log(10)
print(f"\n# positive log-measure share per decade (measure/ln10):")
print(f"# {'k':>6} {'dec7':>8} {'dec8':>8}")
share = {}
for k in KS:
    d7 = posm.get(k, {}).get(7, float('nan')) / ln10; d8 = posm.get(k, {}).get(8, float('nan')) / ln10
    share[k] = (d7, d8)
    print(f"  {k:+.2f} {d7:>8.3f} {d8:>8.3f}")

print("\n# GRADES")
# P1: constant offset for k=-0.90,-0.75: |off(1e9)-off(1e6)|<=0.5
p1 = all(abs(off[k][1] - off[k][0]) <= 0.5 for k in (-0.90, -0.75))
print(f"P1 (k=-0.90,-0.75 offset settles, |diff|<=0.5): "
      f"{', '.join(f'{k:+.2f}:{abs(off[k][1]-off[k][0]):.3f}' for k in (-0.90,-0.75))} -> {'PASS' if p1 else 'FAIL'}")
# P2: |off| grows >=10x for k=-0.25,-0.40 AND shares<=0.02
p2g = all(abs(off[k][1]) >= 10 * abs(off[k][0]) for k in (-0.25, -0.40))
p2s = all(max(share[k]) <= 0.02 for k in (-0.25, -0.40))
print(f"P2 (k=-0.25,-0.40 grow >=10x and share<=0.02): grow {p2g}, share {p2s} -> {'PASS' if (p2g and p2s) else 'FAIL'}")
# P3: shares dec7,dec8: small k<=0.05; large k>=2.0/ln10; -0.6 between
p3a = all(max(share[k]) <= 0.05 for k in (-0.25, -0.40))
p3b = all(min(share[k]) >= 2.0 / ln10 for k in (-0.75, -0.90))
p3c = 0.3 / ln10 < min(share[-0.60]) and max(share[-0.60]) < 2.0 / ln10
print(f"P3 (shares: small<=0.05, large>=0.869, -0.6 between): "
      f"small {p3a}, large {p3b}, mid {p3c} -> {'PASS' if (p3a and p3b and p3c) else 'FAIL'}")
