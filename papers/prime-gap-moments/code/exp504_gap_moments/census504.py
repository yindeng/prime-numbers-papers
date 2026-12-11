"""Exp 504: census of the gap moments E g^k (k = 2, 3, 4) on [A, A + W) with lib gapcov (option p), 20 blocks,
leave-one-block-out jackknife.  L = mean gap = sum g / n (1/lambda, as exp 497);
m_k = E g^k / (k! L^k);  e_k = (1 - m_k) 2L/(k-1) - ln L  (HL limit: ln 2pi + H_{k-1} - 1).
Usage: python3 census504.py A W"""
import os, sys, subprocess, math
from primelab import provenance_line
import primelab
BIN = os.path.join(os.path.dirname(primelab.__file__), 'gapcov')
A = int(float(sys.argv[1])); W = int(float(sys.argv[2])); NB = 20
out = subprocess.run([BIN, str(A), str(A + W), str(NB), 'p'], capture_output=True, text=True, check=True).stdout
rows = [[float(x) for x in l.split()[4:]] for l in out.split('\n') if l.startswith('blk')]


def stats(rs):
    t = [sum(r[i] for r in rs) for i in range(len(rs[0]))]
    n, s1, s2, s3, s4 = t[0], t[1], t[2], t[10], t[11]
    L = s1/n; e = []
    for k, s in ((2, s2), (3, s3), (4, s4)):
        m = s/n/(math.factorial(k)*L**k); e.append((1 - m)*2*L/(k - 1) - math.log(L))
    return e, n, L


full, n, L = stats(rows)
jk = [stats(rows[:i] + rows[i + 1:])[0] for i in range(NB)]
se = [math.sqrt((NB - 1)/NB*sum((x[k] - sum(y[k] for y in jk)/NB)**2 for x in jk)) for k in range(3)]
print(provenance_line())
print('A=%d W=%d n=%d L=%.4f ' % (A, W, n, L) + ' '.join('e%d=%.4f(%.4f)' % (k, full[i], se[i]) for i, k in enumerate((2, 3, 4))), flush=True)
