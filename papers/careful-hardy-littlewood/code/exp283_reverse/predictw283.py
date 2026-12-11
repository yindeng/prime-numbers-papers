"""Exp 283, post hoc (after the failed P2): size-weighted predictions.  The registered M2j/M3j multiplied the class
survival share by the class sum of 1/ln N; but survival (e.g. 5 | N, set by p's last digit) is correlated with the
size of N (that digit is the leading digit of rev(p)).  Here each sample carries its own weight 1/ln N:
  M1w  = sum over p of the exact lock factor at 2, 5, 11 (and 3/2 for 3) / ln N
  M2jw = (survW / SW) / prod_l (1 - 1/l) * S   (shares from the primes p; design283w_*.txt)
  M3jw = same with the random-model population (rough283w_*.txt) -- the a-priori version
Usage: python3 predictw283.py"""
import re, math
L = [l for l in range(2, 1000) if all(l % t for t in range(2, int(l ** .5) + 1))] + [1409, 1933, 2161, 2531, 2689, 3541, 4013, 4093, 4649, 8779, 9091, 9901, 21649, 27961, 52579, 69857, 333667, 459691, 513239, 909091, 1676321, 2071723, 2906161, 5882353, 10838689, 99990001, 121499449, 265371653, 1052788969, 1056689261, 1058313049]
base = 1.0
for l in L: base *= 1 - 1 / l
def load(f):
    out = {}
    for line in open(f):
        if line.startswith('D='):
            d = dict(re.findall(r'(\w+)=([^ ]+)', line)); out[(int(d['D']), int(d['d1']))] = {k: float(v) for k, v in d.items() if k not in ('D', 'd1', 'div')}
    return out
sd = {}
for line in open('model_sd283.txt'):
    m = re.match(r'(D\d+): .*model_sd=(\S+)', line); sd[m[1]] = float(m[2])
for tag in ('D9', 'D11'):
    des, rou, cnt = load(f'design283w_{tag}.txt'), load(f'rough283w_{tag}.txt'), load(f'count283_{tag}.txt')
    T = dict(m1=0, m2=0, m3=0, obs=0)
    for (D, d1), r in sorted(des.items()):
        if D % 2 == 0 or d1 % 2: continue
        m1 = r['M1w']; m2 = r['survW'] / r['SW'] / base * r['S']; q = rou[(D, d1)]; m3 = q['survW'] / q['SW'] / base * r['S']; o = cnt[(D, d1)]['obs']
        for k, v in (('m1', m1), ('m2', m2), ('m3', m3), ('obs', o)): T[k] += v
        print(f"D={D} d1={d1}: obs={o:.0f}  obs/M1w-1={100*(o/m1-1):+.3f}%  obs/M2jw-1={100*(o/m2-1):+.3f}% (z={(o-m2)/math.sqrt(m2):+.1f})  obs/M3jw-1={100*(o/m3-1):+.3f}% (z={(o-m3)/math.sqrt(m3):+.1f})")
    s = math.sqrt(T['m3'] + sd[tag] ** 2)
    print(f"TOTAL {tag}: obs={T['obs']:.0f} M1w={T['m1']:.1f} M2jw={T['m2']:.1f} M3jw={T['m3']:.1f}  obs/M3jw-1={100*(T['obs']/T['m3']-1):+.4f}% z={(T['obs']-T['m3'])/s:+.2f} (sd incl. model {s:.0f})  obs/M2jw-1={100*(T['obs']/T['m2']-1):+.4f}%  obs/M1w-1={100*(T['obs']/T['m1']-1):+.3f}%")
