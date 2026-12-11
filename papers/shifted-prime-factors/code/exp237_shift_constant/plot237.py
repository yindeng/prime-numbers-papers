"""Exp 237 figure -> shift237.png: the second-order offset (share - log(1/c)) * log x for seven shifts p+a,
data at three heights (mean over c = 0.5-0.8) against the predicted constant K_a."""
import os, sys, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab.lpflaw import hist, dens, K_shift
from ana237 import HS, AS, CS
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
SEQ = ['#6ea3e3', '#2a78d6', '#164a8a']
SUP = {12: '¹²', 15: '¹⁵', 18: '¹⁸'}
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, ax = plt.subplots(figsize=(8.5, 4.4))
xs = range(len(AS))
for i, a in enumerate(AS):
    ax.plot([i - 0.32, i + 0.32], [K_shift(a)] * 2, color=INK, lw=2, zorder=3)
for j, h in enumerate(HS):
    Lx = h * math.log(10)
    ys = [sum((dens(hist(f'data237_h{h}_a{a}.txt', 2), c) - math.log(1 / c)) * Lx for c in CS) / 4 for a in AS]
    ax.plot([x - 0.15 + 0.15 * j for x in xs], ys, 'o', ms=6.5, color=SEQ[j], label=f'data, p near 10{SUP[h]}', zorder=4)
ax.plot([], [], color=INK, lw=2, label='predicted K_a (no fit)')
ax.axhline(0, color=INK2, lw=1)
ax.text(len(AS) - 0.6, 0.06, "Pomerance's law exactly", color=INK2, fontsize=8.5, ha='right')
ax.set_xticks(list(xs)); ax.set_xticklabels([f'p{a:+d}' for a in AS])
ax.set_ylabel('(share with P⁺(p+a) > pᶜ − log(1/c)) × log x')
ax.set_title('The correction to Pomerance\'s law depends only on the primes dividing a', color=INK, loc='left')
ax.grid(axis='y', color=GRID, lw=0.8); ax.set_axisbelow(True); ax.legend(frameon=False, fontsize=9, loc='upper left')
fig.tight_layout(); fig.savefig('shift237.png', dpi=150, facecolor='#fcfcfb')
