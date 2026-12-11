"""Exp 283 (M3 added: same as M2 but with densities from the 1000-rough random-model population, rough283_*.txt): predictions for N = p + rev(p) prime, per class (D digits, leading digit d1), and the residue hunt.
  M0 = sum 1/ln N (naive);
  M1 = C(D, d1) * sum 1/ln N, with the a-priori digit locks:
       C = [2 if d1 even else 0] * [5/4 if d1 == 5 else (5/4)(3/4)] * 3/2 * [11/10 if D odd else 0];
  M2 = prod_{l <= 1000} (1 - P_l)/(1 - 1/l) * sum 1/ln N, P_l = measured share of the class's primes with l | N
       (design: no primality test of N).
Hunt: pooled over the graded classes (D odd, d1 even), P_l against 1/l for l not in {2, 3, 5, 11}.
  M3 = the same product with P_l from the random-model population (all 1000-rough integers of the class, no primality
       information; rough283_*.txt), i.e. the a-priori prediction.
Joint versions (main): M2j, M3j = (surviving share)/prod_l (1 - 1/l) * sum 1/ln N, using the measured share of N with
no prime factor in the list at all (no independence across l assumed).
Usage: python3 predict283.py design-or-count files ... --rough rough283_D9.txt rough283_D11.txt"""
import re, sys, math
L = [l for l in range(2, 1000) if all(l % t for t in range(2, int(l ** .5) + 1))] + [1409, 1933, 2161, 2531, 2689, 3541, 4013, 4093, 4649, 8779, 9091, 9901, 21649, 27961, 52579, 69857, 333667, 459691, 513239, 909091, 1676321, 2071723, 2906161, 5882353, 10838689, 99990001, 121499449, 265371653, 1052788969, 1056689261, 1058313049]
args = sys.argv[1:]; rough_files = args[args.index('--rough') + 1:] if '--rough' in args else []
if '--rough' in args: args = args[:args.index('--rough')]
rough = {}; rough_surv = {}
for f in rough_files:
    for line in open(f):
        if not line.startswith('D='): continue
        d = dict(re.findall(r'(\w+)=([^ ]+)', line)); s = float(d['samp'])
        rough[(int(d['D']), int(d['d1']))] = [float(x) / s for x in d['div'].split(',')]
        rough_surv[(int(d['D']), int(d['d1']))] = float(d['surv']) / s
rows = []
for f in args:
    for line in open(f):
        if not line.startswith('D='): continue
        d = dict(re.findall(r'(\w+)=([^ ]+)', line))
        rows.append(dict(D=int(d['D']), d1=int(d['d1']), n=float(d['n']), S=float(d['S']), samp=float(d['samp']),
                         obs=float(d['obs']) if 'obs' in d else None, surv=float(d['surv']), div=[float(x) for x in d['div'].split(',')]))
def C(D, d1):
    if d1 % 2 or D % 2 == 0: return 0.0
    return 2 * (1.25 if d1 == 5 else 1.25 * 0.75) * 1.5 * 1.1
tot = {}
for r in rows:
    if r['D'] % 2 == 0 or r['d1'] % 2: continue
    F = 1.0
    for l, k in zip(L, r['div']): F *= (1 - k / r['samp']) / (1 - 1 / l)
    F3 = 1.0
    for l, P in zip(L, rough.get((r['D'], r['d1']), [1 / l for l in L])): F3 *= (1 - P) / (1 - 1 / l)
    base = 1.0
    for l in L: base *= 1 - 1 / l
    m0, m1, m2, m3 = r['S'], C(r['D'], r['d1']) * r['S'], F * r['S'], F3 * r['S']
    m2j = r['surv'] / r['samp'] / base * r['S']; m3j = rough_surv.get((r['D'], r['d1']), base) / base * r['S']
    s = f"D={r['D']} d1={r['d1']} n={r['n']:.0f} M0={m0:.1f} M1={m1:.1f} M2={m2:.1f} M3={m3:.1f} M2/M1-1={100*(m2/m1-1):+.3f}% M3/M1-1={100*(m3/m1-1):+.3f}% M2j/M1-1={100*(m2j/m1-1):+.3f}% M3j/M1-1={100*(m3j/m1-1):+.3f}%"
    if r['obs'] is not None: s += f" obs={r['obs']:.0f} obs/M1-1={100*(r['obs']/m1-1):+.3f}% z(M1)={(r['obs']-m1)/math.sqrt(m1):+.2f} z(M2)={(r['obs']-m2)/math.sqrt(m2):+.2f} z(M3)={(r['obs']-m3)/math.sqrt(m3):+.2f} z(M2j)={(r['obs']-m2j)/math.sqrt(m2j):+.2f} z(M3j)={(r['obs']-m3j)/math.sqrt(m3j):+.2f}"
    print(s)
    t = tot.setdefault(r['D'], dict(m0=0, m1=0, m2=0, m3=0, m2j=0, m3j=0, obs=0, samp=0, div=[0.0] * len(L)))
    t['m0'] += m0; t['m1'] += m1; t['m2'] += m2; t['m3'] += m3; t['m2j'] += m2j; t['m3j'] += m3j; t['obs'] += r['obs'] or 0; t['samp'] += r['samp']
    t['div'] = [a + b for a, b in zip(t['div'], r['div'])]
for D, t in sorted(tot.items()):
    s = f"TOTAL D={D}: M0={t['m0']:.1f} M1={t['m1']:.1f} M2={t['m2']:.1f} M3={t['m3']:.1f} M2/M1-1={100*(t['m2']/t['m1']-1):+.4f}% M3/M1-1={100*(t['m3']/t['m1']-1):+.4f}% M2j={t['m2j']:.1f} M3j={t['m3j']:.1f} M2j/M1-1={100*(t['m2j']/t['m1']-1):+.4f}% M3j/M1-1={100*(t['m3j']/t['m1']-1):+.4f}%"
    if rows[0]['obs'] is not None: s += f" obs={t['obs']:.0f} obs/M1-1={100*(t['obs']/t['m1']-1):+.4f}% z(M1)={(t['obs']-t['m1'])/math.sqrt(t['m1']):+.2f} z(M2)={(t['obs']-t['m2'])/math.sqrt(t['m2']):+.2f} z(M3)={(t['obs']-t['m3'])/math.sqrt(t['m3']):+.2f} z(M2j)={(t['obs']-t['m2j'])/math.sqrt(t['m2j']):+.2f} z(M3j)={(t['obs']-t['m3j'])/math.sqrt(t['m3j']):+.2f}"
    print(s)
    zs = []
    for l, k in zip(L, t['div']):
        if l in (2, 3, 5, 11): continue
        e = t['samp'] / l; z = (k - e) / math.sqrt(e * (1 - 1 / l)); zs.append((abs(z), l, k / t['samp'] * l - 1, z))
    zs.sort(reverse=True)
    chi = sum(z[3] ** 2 for z in zs)
    print(f"  hunt D={D}: chi2 over {len(zs)} primes l <= 1000 (not 2,3,5,11) = {chi:.1f}; largest |z|: " +
          ", ".join(f"l={l} ({100*dv:+.2f}%, z={z:+.1f})" for _, l, dv, z in zs[:6]))
