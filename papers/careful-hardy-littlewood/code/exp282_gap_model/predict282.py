"""Exp 282: the a-priori prediction.  For each prime p in (1e10, 1e11] with gap g (design282.txt: sums of exp 281's M1
per gap and quarter-decade bin; n = p + 2g is never used), predicted count = sum M1 * (1 + delta(g, bin)), with delta
from HL's random model (model282_z1000_<center>.txt, bin centres 10.125 ... 10.875).  g > 300: delta = 0.
Usage: python3 predict282.py design282.txt|count282.txt [z]   (with a count file, also prints obs and z-scores)
z(pred) uses the corrected model's own binomial variance plus the model's chunk error; z(M1) uses M1's variance.
A missing model file for the requested z is an error (the first version silently fell back to z = 1000)."""
import re, sys, math
z = sys.argv[2] if len(sys.argv) > 2 else '1000'
centres = ['10.125', '10.375', '10.625', '10.875']
delta = {}
for k, c in enumerate(centres):
    fn = f'model282_z{z}_{c}.txt'
    try: f = open(fn)
    except FileNotFoundError: sys.exit(f'missing model file {fn}: run model282 at this z and height first')
    for line in f:
        m = re.match(r'g=(\d+) .*delta=(\S+) se=(\S+)', line)
        if m: delta[(int(m[1]), k)] = (float(m[2]), float(m[3]))
rows = [dict((a, float(b)) for a, b in re.findall(r'(\w+)=([-\d.e+]+)', l)) for l in open(sys.argv[1]) if l.startswith('g=')]
have_obs = 'obs' in rows[0]
tot = dict(M1=0, P=0, v=0, vp=0, vm=0, obs=0); byg = {}
for r in rows:
    g, k = int(r['g']), int(r['bin'])
    d, se = delta.get((g, k), (0.0, 0.0))
    f = 1 + d; P = r['M1'] * f
    vp = f * r['M1'] - f * f * (r['M1'] - r['v1'])     # binomial variance of the corrected probabilities f*q
    for key, val in (('M1', r['M1']), ('P', P), ('v', r['v1']), ('vp', vp), ('vm', (r['M1'] * se) ** 2), ('obs', r.get('obs', 0))):
        tot[key] += val; byg.setdefault(g, dict(M1=0, P=0, v=0, vp=0, vm=0, obs=0))[key] += val
def line(lbl, t):
    s = f"{lbl}: M1={t['M1']:.1f}  predicted={t['P']:.1f}  (predicted/M1-1={100*(t['P']/t['M1']-1):+.3f}%)  sd_stat={math.sqrt(t['vp']):.1f}  sd_model={math.sqrt(t['vm']):.1f}"
    if have_obs:
        sd = math.sqrt(t['vp'] + t['vm'])
        s += f"  obs={t['obs']:.0f}  obs/M1-1={100*(t['obs']/t['M1']-1):+.3f}%  z(pred)={(t['obs']-t['P'])/sd:+.2f}  z(M1)={(t['obs']-t['M1'])/math.sqrt(t['v']):+.1f}"
    print(s)
print(f"# z = {z}")
line('total', tot)
for g in range(6, 61, 6): line(f'g={g}', byg[g])
