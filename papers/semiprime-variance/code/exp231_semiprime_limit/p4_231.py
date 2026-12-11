"""Exp 231 P4 (descriptive): the large-x law against exp 229's measured V_k (its committed anaA.json / anaB.json) and
against exp 229's finite-x predictions.  usage: python3 p4_231.py"""
import os, sys, json, math
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab.zmeasure import Vstar
from law231 import V_int, H as HC

E229 = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../exp229_semiprime_variance')
print(provenance_line())
cache = {}


def coeffs(th):
    """v_aa needed for k <= 4 at an arbitrary theta (same DFT as coef231, r = 0.4, N = 16)."""
    import cmath
    if th in cache: return cache[th]
    N, r = 16, 0.4
    zs = [r * cmath.exp(2j * cmath.pi * j / N) for j in range(N)]
    F = {(j, l): complex(Vstar(zs[j], zs[l], th)) for j in range(N) for l in range(N) if (j, l) <= ((-j) % N, (-l) % N)}
    G = lambda j, l: F[(j, l)] if (j, l) in F else F[((-j) % N, (-l) % N)].conjugate()
    v = [[sum(G(j, l) * zs[j] ** -a * zs[l] ** -b for j in range(N) for l in range(N)).real / N ** 2 for b in range(4)] for a in range(4)]
    cache[th] = v; return v


A = json.load(open(os.path.join(E229, 'anaA.json'))); B = json.load(open(os.path.join(E229, 'anaB.json')))
print('set A: height theta k  V_meas   V_229pred  V_law   meas-law')
for r in A:
    if r['th'] > 0.4: continue
    x0 = 10.0 ** r['e']; N = {9: 2e8}.get(r['e'], 1e9); l = math.log(math.log(x0 + N / 2))
    Vl = V_int(coeffs(r['th']), r['k'], l)
    print(f'  1e{r["e"]:<2d} {r["th"]:.1f} {r["k"]}  {r["V"]:.4f}  {r["Vp"]:.4f}  {Vl:.4f}  {r["V"] - Vl:+.4f}', flush=True)
print('set B (X = 2^34, l at 1.5X): i theta k  V_meas  V_229pred  V_law  meas-law')
l = math.log(math.log(1.5 * 2 ** 34))
for r in B:
    if r['i'] not in (10, 13, 16, 19): continue
    Vl = V_int(coeffs(round(r['i'] / 34, 6)), r['k'], l)
    print(f'  {r["i"]} {r["th"]:.3f} {r["k"]}  {r["V"]:.4f}  {r["Vp"]:.4f}  {Vl:.4f}  {r["V"] - Vl:+.4f}', flush=True)
