"""Exp 281: grade pred281.txt from count281_1e10.txt.  Usage: python3 grade281.py
Each M2_z residual is standardised by the binomial variance of that model (v2_100, v2_1000); the first version
used the M2_100 variance for M2_1000 too (review finding), which overstated M2_1000's spread."""
import re
rows = {}
for line in open('count281_1e10.txt'):
    if line.startswith('#') or line.startswith('calib'): continue
    key = line.split(' n=')[0]; rows[key] = {k: float(v) for k, v in re.findall(r'(\w+)=([-\d.einf]+)', line.split(' n=', 1)[1] and 'n=' + line.split(' n=', 1)[1])}
ok = lambda b: 'PASS' if b else 'FAIL'
D = [rows['dec=1e8'], rows['dec=1e9']]
for name, r in zip(['(1e8,1e9]', '(1e9,1e10]'], D):
    s100, s1000 = r['v2_100'] ** .5, r['v2_1000'] ** .5
    print(f"{name}: obs={r['obs']:.0f}  obs/M0={r['obs']/r['M0']:.4f}  obs/M1-1={100*(r['obs']/r['M1']-1):+.3f}%  "
          f"obs/M2_100-1={100*(r['obs']/r['M2_100']-1):+.3f}%  obs/M2_1000-1={100*(r['obs']/r['M2_1000']-1):+.3f}%  obs/M2_10000-1={100*(r['obs']/r['M2_10000']-1):+.3f}%  "
          f"z(M1)={(r['obs']-r['M1'])/r['v1']**.5:+.1f}  z(M2_100)={(r['obs']-r['M2_100'])/s100:+.1f}  z(M2_1000)={(r['obs']-r['M2_1000'])/s1000:+.2f}")
p1 = all(.45 <= r['obs'] / r['M0'] <= .55 for r in D) and rows['gmod6=2 (p>1e8)']['obs'] == 0 and rows['gmod6=4 (p>1e8)']['obs'] == 0
print('P1:', ok(p1))
print('P2:', ok(all(.009 <= r['obs'] / r['M1'] - 1 <= .016 for r in D)))
print('P3:', ok(all(abs(r['obs'] / r['M2_1000'] - 1) <= .0025 for r in D)))
print('P4:', ok(all(abs(r['obs'] - r['M2_1000']) < abs(r['obs'] - r['M2_100']) for r in D)))
p5 = True
for g in range(6, 61, 6):
    r = rows[f'g={g} (p>1e8)']; sd = r['v2_1000'] ** .5; sd_old = r['v2_100'] ** .5; pr = r['M2_1000'] / r['M1'] - 1; ob = r['obs'] / r['M1'] - 1
    sign_ok = abs(pr) <= .005 or (pr > 0) == (ob > 0); close = abs(r['obs'] - r['M2_1000']) <= max(3 * sd, .004 * r['M1'])
    p5 &= sign_ok and close
    print(f"  g={g:3d}: obs/M1-1={100*ob:+.2f}%  M2_1000/M1-1={100*pr:+.2f}%  M2_100/M1-1={100*(r['M2_100']/r['M1']-1):+.2f}%  (obs-M2_1000)/sd={(r['obs']-r['M2_1000'])/sd:+.2f}  [with the M2_100 spread: {(r['obs']-r['M2_1000'])/sd_old:+.1f}]  {'' if sign_ok and close else 'MISS'}")
print('P5:', ok(p5))
