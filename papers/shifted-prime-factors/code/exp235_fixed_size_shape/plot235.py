"""Exp 235: figure. (a) share of primes p near 1e18 by k = Omega(p+2): data, random odd numbers, bell curve;
(b) ratio to random odd numbers by k at four heights, with the extra-factor law and R_inf. -> shape235.png"""
import math
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
exec(open('values235.py').read().split('data = len')[0])
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
S1, S2 = '#2a78d6', '#eb6834'
SEQ = ['#a9c9f0', '#6ea3e3', '#2a78d6', '#164a8a']   # one hue, light -> dark = low -> high
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False})
fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.2))
# (a)
dat = load('data235_h18.txt'); mod = load('model235_h18.txt')
P, B = dat[4], mod[2]; k = np.arange(1, 15)
L = math.log(math.log(1e18))
bell = np.array([0.5 * (math.erf((kk + 0.5 - L) / math.sqrt(2 * L)) - math.erf((kk - 0.5 - L) / math.sqrt(2 * L))) for kk in k])
a.bar(k, P[k] / P.sum() * 100, width=0.62, color=S1, label='p + 2, p prime (data)', zorder=2)
a.plot(k, B[k] / B.sum() * 100, color=S2, lw=2, marker='o', ms=5, label='random odd number, same size', zorder=3)
a.plot(k, bell * 100, color=INK2, lw=1.5, ls='--', label='bell curve (Erdős–Kac)', zorder=3)
a.set_xlabel('k = number of prime factors (with multiplicity)'); a.set_ylabel('share of primes p (%)')
a.set_title('p near 10¹⁸', color=INK, loc='left'); a.set_xticks(range(1, 15)); a.grid(axis='y', color=GRID, lw=0.8); a.set_axisbelow(True)
a.legend(frameon=False, fontsize=9)
# (b)
for i, h in enumerate(HS):
    dat = load(f'data235_h{h}.txt'); mod = load(f'model235_h{h}.txt'); P, B = dat[4], mod[2]
    kk = np.array([x for x in range(1, 17) if P[x] >= 200])
    b.plot(kk, P[kk] / B[kk], color=SEQ[i], lw=2, marker='o', ms=4.5, label='p near 10' + {12: '¹²', 14: '¹⁴', 16: '¹⁶', 18: '¹⁸'}[h])
mod = load('model235_h18.txt'); B = mod[2]; T = np.convolve(B, t)[:K]; kk = np.arange(1, 17)
b.plot(kk, T[kk] / B[kk], color=INK2, lw=1.5, ls=':', label='extra-factor law, no size bite (10¹⁸)')
b.axhline(RINF, color=INK2, lw=1, ls='--'); b.text(1.2, RINF + 0.03, 'tail limit 1.909', color=INK2, fontsize=9)
b.axhline(1, color=GRID, lw=1)
b.set_xlabel('k'); b.set_ylabel('count for p + 2  ÷  count for random odd')
b.set_title('How p + 2 differs from a random odd number', color=INK, loc='left')
b.set_xticks(range(1, 17)); b.grid(axis='y', color=GRID, lw=0.8); b.set_axisbelow(True); b.set_ylim(0.5, 2.25)
b.legend(frameon=False, fontsize=9, loc='lower right')
fig.tight_layout(); fig.savefig('shape235.png', dpi=150, facecolor='#fcfcfb')
