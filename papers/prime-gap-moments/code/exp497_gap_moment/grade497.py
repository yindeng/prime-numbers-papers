"""Exp 497: grade pred497.txt."""
import os, re, math, glob, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__)); ok = lambda b: 'pass' if b else 'FAIL'
rd = lambda fn: [dict((k, float(v)) for k, v in re.findall(r'(\w+)=([\d.e+-]+)', l)) for l in open(fn) if l.startswith('A=')]
dev = rd(os.path.join(here, 'devcensus497_out.txt')); fr = []
for fn in sorted(glob.glob(os.path.join(here, 'census497_*_out.txt'))): fr += rd(fn)
fr.sort(key=lambda d: d['A'])
pred = {16: -1.9487, 17: -1.9449, 18: -1.9415}
m1 = True
for d in fr:
    k = round(math.log10(d['A'])); tol = max(2.5*d['se'], 0.004); dv = d['c_V'] - pred[k]; m1 = m1 and abs(dv) <= tol
    print('k=%d c_V=%.4f se=%.4f pred=%.4f diff=%+.4f tol=%.4f' % (k, d['c_V'], d['se'], pred[k], dv, tol))
d15 = [d for d in dev if round(math.log10(d['A'])) == 15][0]; d18 = [d for d in fr if round(math.log10(d['A'])) == 18][0]
dd = d18['c_V'] - d15['c_V']; cs = math.hypot(d18['se'], d15['se'])
print('M1 within tolerance of fit F -> %s' % ok(len(fr) == 3 and m1))
print('M2 c_V(1e18) - c_V(1e15) = %+.4f, 1.5 x se = %.4f -> %s' % (dd, 1.5*cs, ok(dd > 1.5*cs)))
out = subprocess.run([sys.executable, os.path.join(here, 'fit497.py'), os.path.join(here, 'devcensus497_out.txt')] + sorted(glob.glob(os.path.join(here, 'census497_*_out.txt'))), capture_output=True, text=True).stdout
print(out.strip())
chiF = float(re.search(r'F: .*chi2=([\d.]+) \(dof (\d+)\)', out)[1]); dof = int(re.search(r'F: .*chi2=([\d.]+) \(dof (\d+)\)', out)[2])
print('M3 fit F chi2/dof = %.2f <= 2 -> %s' % (chiF/dof, ok(len(fr) == 3 and chiF/dof <= 2)))
print('M4 -1.9656 below each fresh c_V by > 2 se -> %s' % ok(len(fr) == 3 and all(d['c_V'] - (-1.9656) > 2*d['se'] for d in fr)))
