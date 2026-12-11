"""Exp 285: predictions per sequence (A: h = 2 P+(p-1), buckets by k = (p-1)/q; B: h = tau(p-1), buckets by tau).
  plain   = sum over primes of S(h)/ln N (design285.txt or count285.txt)
  model   = sum over buckets of plain * (surv/hl) from the random model (model285.txt; a priori, no primality of p or N)
  primes  = the same ratio measured on the real primes (primesratio285.txt; uses N's small factors: a diagnostic)
Usage: python3 predict285.py design285.txt|count285.txt"""
import re, sys, math
def load(f):
    out = {}
    for l in open(f):
        if l.startswith('#'): continue
        s, rest = l.split(' ', 1); d = dict(re.findall(r'(\w+)=([^ ]+)', rest)); out[(s, int(d['bucket']))] = d
    return out
D, M, P = load(sys.argv[1]), load('model285.txt'), load('primesratio285.txt')
for s in 'AB':
    t = dict(plain=0, model=0, primes=0, obs=0, var=0, missing=0)
    for (q, b), d in D.items():
        if q != s: continue
        pl = float(d['plain'])
        def ratio(T):
            m = T.get((q, b)); return float(m['surv']) / float(m['hl']) if m and float(m['hl']) > 0 else None
        rm, rp = ratio(M), ratio(P)
        if rm is None: t['missing'] += pl; rm = 1.0
        t['plain'] += pl; t['model'] += pl * rm; t['primes'] += pl * (rp if rp is not None else 1.0)
        if 'obs' in d: t['obs'] += float(d['obs'])
    s_ = f"{s}: plain={t['plain']:.1f} model={t['model']:.1f} ({100*(t['model']/t['plain']-1):+.3f}%) primes-ratio={t['primes']:.1f} ({100*(t['primes']/t['plain']-1):+.3f}%) no-model-buckets carry {t['missing']:.1f}"
    if t['obs']: s_ += f" obs={t['obs']:.0f} obs/plain-1={100*(t['obs']/t['plain']-1):+.3f}% z(plain)={(t['obs']-t['plain'])/math.sqrt(t['plain']):+.1f} z(model)={(t['obs']-t['model'])/math.sqrt(t['model']):+.1f}"
    print(s_)
