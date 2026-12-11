"""Exp 499: census of gap moments on [A, A + W) with gapcov499 (20 blocks, OpenMP), pooled, leave-one-block-out
jackknife errors.  L = <ln p_n>,  lambda = 1/L;  Cov_j = <g_n g_{n+j}> - <g>^2;  kappa_j = -j Cov_j / L (exp 36's
-j gamma_j / ln x);  c_V = (lambda^2 Var g - 1 + lambda ln(1/lambda))/lambda with lambda = n / sum g (exp 497).
Usage: python3 census499.py A W"""
import os, sys, subprocess, math
here = os.path.dirname(os.path.abspath(__file__))
A = int(float(sys.argv[1])); W = int(float(sys.argv[2])); NB = 20
out = subprocess.run([os.path.join(here, 'gapcov499'), str(A), str(A + W), str(NB)], capture_output=True, text=True, check=True).stdout
rows = [[float(x) for x in l.split()[4:]] for l in out.split('\n') if l.startswith('blk')]


def stats(rs):
    t = [sum(r[i] for r in rs) for i in range(len(rs[0]))]
    n, s1, s2 = t[0], t[1], t[2]; gg = t[3:9]; L = t[9]/n
    m = s1/n; lam = n/s1; var = s2/n - m*m
    cV = (lam*lam*var - 1 + lam*math.log(1/lam))/lam
    kap = [-(j + 1)*(gg[j]/n - m*m)/L for j in range(6)]
    return [cV] + kap, n, L


full, n, L = stats(rows)
jk = [stats(rows[:i] + rows[i + 1:])[0] for i in range(NB)]
se = []
for k in range(len(full)):
    mj = sum(x[k] for x in jk)/NB; se.append(math.sqrt((NB - 1)/NB*sum((x[k] - mj)**2 for x in jk)))
print('A=%d W=%d n=%d L=%.4f c_V=%.4f(%.4f) ' % (A, W, n, L, full[0], se[0]) +
      ' '.join('k%d=%.4f(%.4f)' % (j + 1, full[j + 1], se[j + 1]) for j in range(6)), flush=True)
