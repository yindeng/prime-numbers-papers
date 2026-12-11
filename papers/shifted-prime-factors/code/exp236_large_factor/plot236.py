"""Exp 236 figure -> large236.png. (a) share of primes with P+(p+2) > p^c: data at 1e12 and 1e18, Pomerance's
log(1/c), and the region still allowed by theorems; (b) the second-order offset (delta - log(1/c)) * log x."""
import math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from ana236 import HS, NB, hist, dens, dickman
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
S1, S2 = '#2a78d6', '#eb6834'
SEQ = ['#a9c9f0', '#6ea3e3', '#2a78d6', '#164a8a']
SUP = {12: '¹²', 14: '¹⁴', 16: '¹⁶', 18: '¹⁸'}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.3))
cs = np.linspace(0.25, 0.99, 75)
# proven region: lower bound 1 - c on [1/4, 1/2] (Luca et al.), 1/2 at c = 1/2 (Goldfeld), else 0 shown;
# upper bound -3.5 log c for c >= 0.7515 (Ding-Wang), else 1
lo = np.where(cs <= 0.5, 1 - cs, 0.0); hi = np.where(cs >= 0.7515, np.minimum(1, -3.5 * np.log(cs)), 1.0)
a.fill_between(cs, lo, hi, color='#dddcd6', label='still allowed by theorems')
pom = [1 - dickman(1 / c) for c in cs]
a.plot(cs, pom, color=INK2, lw=1.5, ls='--', label='Pomerance conjecture (random integers)')
for h, col in ((12, SEQ[1]), (18, SEQ[3])):
    D = hist(f'data236_h{h}.txt', 2); cc = np.arange(0.25, 0.991, 0.02)
    a.plot(cc, [dens(D, c) for c in cc], 'o', ms=3.5, color=col, label=f'p + 2, p near 10{SUP[h]} (data)')
a.set_xlabel('c'); a.set_ylabel('share of primes p with a prime factor of p + 2 above pᶜ')
a.set_title('Large prime factors of p + 2', color=INK, loc='left'); a.set_ylim(0, 1.02)
a.grid(axis='y', color=GRID, lw=0.8); a.set_axisbelow(True); a.legend(frameon=False, fontsize=8.5, loc='lower left')
cc = np.arange(0.5, 0.951, 0.01)
for i, h in enumerate(HS):
    D = hist(f'data236_h{h}.txt', 2); Lx = h * math.log(10)
    b.plot(cc, [(dens(D, c) - math.log(1 / c)) * Lx for c in cc], color=SEQ[i], lw=2, label=f'p + 2, p near 10{SUP[h]}')
    B = hist(f'model236_h{h}.txt', 1)
    b.plot(cc, [(dens(B, c) - math.log(1 / c)) * Lx for c in cc], color=SEQ[i], lw=1, ls=':')
b.axhline(0.736541, color=INK2, lw=1, ls='--'); b.text(0.505, 0.76, 'γ + log 2 − Σ log ℓ/(ℓ−1)² = 0.737', color=INK2, fontsize=9)
b.axhline(1.270363, color=INK2, lw=1, ls='--'); b.text(0.505, 1.295, 'random odd numbers: γ + log 2 = 1.270 (dotted)', color=INK2, fontsize=9)
b.set_xlabel('c'); b.set_ylabel('(share − log(1/c)) × log x')
b.set_title('The correction to the conjecture, scaled by log x', color=INK, loc='left'); b.set_ylim(0.4, 1.5)
b.grid(axis='y', color=GRID, lw=0.8); b.set_axisbelow(True); b.legend(frameon=False, fontsize=8.5, loc='lower left', ncol=2)
fig.tight_layout(); fig.savefig('large236.png', dpi=150, facecolor='#fcfcfb')
