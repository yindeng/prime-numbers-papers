"""Exp 497: weighted fits of c_V(L) from census497 outputs.
  F (fixed asymptote): c_V = -ln(2 pi) + a ln(L)/L + b/L
  G (free asymptote):  c_V = c + a ln(L)/L + b/L
  N (no drift):        c_V = c
Prints fitted parameters, chi^2, and predictions at L = ln(10^16), ln(10^17), ln(10^18).
Usage: python3 fit497.py file [file ...]"""
import sys, re, math, numpy as np
rows = []
for fn in sys.argv[1:]:
    for l in open(fn):
        if l.startswith('A='): d = dict(re.findall(r'(\w+)=([\d.e+-]+)', l)); rows.append((float(d['L']), float(d['c_V']), float(d['se'])))
L, c, se = map(np.array, zip(*rows)); w = 1/se
c0 = -math.log(2*math.pi)
def fit(cols, y):
    A = np.vstack(cols).T; x, *_ = np.linalg.lstsq(A*w[:, None], y*w, rcond=None); r = (A@x - y)/se; return x, float((r*r).sum())
xF, chiF = fit([np.log(L)/L, 1/L], c - c0); xG, chiG = fit([np.ones_like(L), np.log(L)/L, 1/L], c); xN, chiN = fit([np.ones_like(L)], c)
print('points=%d' % len(L))
print('F: a=%.3f b=%.3f chi2=%.2f (dof %d)' % (xF[0], xF[1], chiF, len(L) - 2))
print('G: c=%.3f a=%.3f b=%.3f chi2=%.2f (dof %d)' % (xG[0], xG[1], xG[2], chiG, len(L) - 3))
print('N: c=%.4f chi2=%.2f (dof %d)' % (xN[0], chiN, len(L) - 1))
for k in (16, 17, 18):
    l = k*math.log(10)
    print('k=%d L=%.3f F=%.4f G=%.4f N=%.4f' % (k, l, c0 + xF[0]*math.log(l)/l + xF[1]/l, xG[0] + xG[1]*math.log(l)/l + xG[2]/l, xN[0]))
