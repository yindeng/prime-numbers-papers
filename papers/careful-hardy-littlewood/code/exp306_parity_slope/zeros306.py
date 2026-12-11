"""Exp 306 post hoc: the zero of P_x(z) = sum_k N_k z^k nearest -1, across Polya's counterexample range.
Reads polya306_out.txt.  Usage: python3 zeros306.py > polya306_zeros.txt"""
import collections, mpmath as mp
mp.mp.dps = 60
N = collections.defaultdict(dict)
for l in open('polya306_out.txt'):
    if l.startswith('N '): _, x, k, c = l.split(); N[int(x)][int(k)] = int(c)
print("Post hoc: the zero of P_x near -1 across Polya's counterexample range (L(x) > 0 first at x = 906150257)")
for x in sorted(N):
    K = max(N[x]); roots = mp.polyroots([mp.mpf(N[x].get(k, 0)) for k in range(K, -1, -1)], maxsteps=500, extraprec=400)
    r = min(roots, key=lambda r: abs(r + 1)); L = sum(c * (-1) ** k for k, c in N[x].items())
    print(f"  x={x}: L(x)={L:+d}  zero near -1: {mp.nstr(mp.re(r), 15)} (imag {mp.nstr(mp.im(r), 3)})  |z| {'<' if abs(r) < 1 else ('=' if abs(r) == 1 else '>')} 1")
