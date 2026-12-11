"""Exp 497: run gapwin497 (C) on 20 equal blocks of a window [A, A + W) (4 in parallel) and report the pooled
statistics and jackknife errors:  lambda = n / sum g (1 / mean gap), L = 1/lambda,
  v = lambda^2 Var g,  c_V = (v - 1 + lambda ln(1/lambda)) / lambda   (exp 36's (3.3)),
  e2 = E g^2 / L^2,    c2 = (E g^2 - 2 L^2 + L ln L) / L               (E g^2 = 2L^2 - L ln L + c2 L; c2 = c_V + (E g - L)^2/L... = c_V here)
Usage: python3 census497.py A W [blocks]"""
import os, sys, subprocess, math, re
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__)); exe = os.path.join(here, 'gapwin497')
A = int(float(sys.argv[1])); W = int(float(sys.argv[2])); nb = int(sys.argv[3]) if len(sys.argv) > 3 else 20
edges = [A + W*i//nb for i in range(nb + 1)]
run = lambda i: dict(re.findall(r'(\w+)=([\d.e+-]+)', subprocess.run([exe, str(edges[i]), str(edges[i + 1])], capture_output=True, text=True).stdout))
with ThreadPoolExecutor(4) as ex: R = list(ex.map(run, range(nb)))
S = [(float(r['n']), float(r['sumg']), float(r['sumg2'])) for r in R]


def stats(rows):
    n = sum(r[0] for r in rows); s1 = sum(r[1] for r in rows); s2 = sum(r[2] for r in rows)
    lam = n/s1; m2 = s2/n; var = m2 - (s1/n)**2; v = lam*lam*var
    return v, (v - 1 + lam*math.log(1/lam))/lam, 1/lam


v, cV, L = stats(S); jk = [stats(S[:i] + S[i + 1:])[1] for i in range(nb)]; mj = sum(jk)/nb
se = math.sqrt((nb - 1)/nb*sum((x - mj)**2 for x in jk))
print('A=%d W=%d n=%d L=%.4f lnx=%.4f v=%.6f c_V=%.4f se=%.4f' % (A, W, sum(r[0] for r in S), L, math.log(A + W/2), v, cV, se), flush=True)
