# Exp 370: grade T1-T3 and summarize T4 (pred370.txt).
import re, math, collections
chk = open('check370_out.txt').read(); m = int(re.search(r'mismatches=(\d+)', chk)[1])
print('T1 automaton = direct count at 2^L, L in {10,16,20,24}, odd a <= 101: mismatches', m, '->', 'PASS' if m == 0 else 'FAIL')
R = {}
for l in open('theory370_out.txt'):
    if l.startswith('RATE'):
        d = dict(re.findall(r'(\w+)=([^ ]+)', l)); R[int(d['a'])] = d
r = lambda a: float(R[a]['rho'])
t2 = r(11) > math.sqrt(2) and r(3) < math.sqrt(2)
print('T2 rho_11 = %.6f (> sqrt2 = %.6f: %s); rho_3 = %.6f (< sqrt2: %s) -> %s' % (r(11), math.sqrt(2), r(11) > math.sqrt(2), r(3), r(3) < math.sqrt(2) - 1e-9, 'PASS' if t2 else 'FAIL'))
fr = {}
for l in open('fresh370_out.txt'):
    if l.startswith('FRESH'): d = dict(re.findall(r'(\w+)=([^ ]+)', l)); fr[int(d['a'])] = d
t3 = fr[11]['direct'] == fr[11]['exact_dp'] and float(fr[11]['z']) > 10
print('T3 a=11 at N=1e9: direct %s, digit DP %s, z %s -> %s' % (fr[11]['direct'], fr[11]['exact_dp'], fr[11]['z'], 'PASS' if t3 else 'FAIL'))
# T4: effective exponent (start-reachable growth) vs coin -1/2
eff = {a: float(d['eff']) for a, d in R.items()}
slow = [a for a in eff if eff[a] > 0.5 + 0.01]; fast = [a for a in eff if eff[a] < 0.5 - 0.01]; coin = [a for a in eff if abs(eff[a] - 0.5) <= 0.01]
print('T4 odd a <= 1001 (%d values): slower than coin (eff > 0.51) %d, coin-rate (|eff-0.5| <= 0.01) %d, faster %d' % (len(eff), len(slow), len(coin), len(fast)))
top = sorted(eff, key=lambda a: -eff[a])[:15]
print('    slowest decay (largest eff):', ', '.join('%d(%s, exp %.3f)' % (a, R[a]['bin'], eff[a] - 1) for a in top))
by_mod = collections.defaultdict(list)
for a in eff: by_mod[a % 8].append(eff[a])
print('    mean eff by a mod 8:', {k: round(sum(v) / len(v), 3) for k, v in sorted(by_mod.items())})
by3 = {k: round(sum(eff[a] for a in eff if (a % 3 == 0) == k) / sum(1 for a in eff if (a % 3 == 0) == k), 3) for k in (True, False)}
print('    mean eff, a divisible by 3 vs not:', by3)
