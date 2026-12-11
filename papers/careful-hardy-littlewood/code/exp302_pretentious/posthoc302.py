"""Exp 302 POST HOC: the registered echo formula applied to exp 301's ranges (2 <= n <= 1e9 and 1e9 < n <= 3e9), whose
measured S_a are in exp 301's committed outputs (hunt301_1e9.txt, fresh301_out.txt; read-only data files).
Usage: python3 posthoc302.py > posthoc302_out.txt  (needs posthoc_predict302.txt from ./echo302 predict f 2 1000000001
and ./echo302 predict f 1000000001 3000000001, f = 0, 1)"""
import re
P = {}; cur = None
for l in open('posthoc_predict302.txt'):
    if l.startswith('# echo302'): t = l.split(); cur = (int(t[3].split('=')[1]), int(t[4].split('=')[1])); P[cur] = {}
    elif l.startswith('P '): a, n, p = map(int, l.split()[1:]); P[cur][a] = (n, p)
H = {}
for l in open('../exp301_admissibility/hunt301_1e9.txt'):
    m = re.match(r'F (\d) "[^"]*" (.*)', l)
    if m and int(m[1]) < 2:
        v = list(map(int, m[2].split())); H[int(m[1])] = {a: (v[3 + 3*(a-1)], v[4 + 3*(a-1)]) for a in range(1, 9)}
G = {}
for l in open('../exp301_admissibility/fresh301_out.txt'):
    if l.startswith('G '):
        t = list(map(int, l.split()[1:])); G[t[0]] = {a: (t[3 + 2*(a-1)], t[4 + 2*(a-1)]) for a in range(1, 9)}
print("POST HOC: exp 302's echo formula on exp 301's ranges (S_a from exp 301; V_a = N_a + 2 P_a)")
for f, name in ((0, 'floor(n sqrt2)'), (1, 'floor(n pi)')):
    for rng, data in (((f, 2), H[f]), ((f, 1000000001), G[f])):
        pp = P[rng]; Tn = Tp = 0
        for a in range(1, 7):
            S, N = data[a]; V = pp[a][0] + 2 * pp[a][1]; Tn += S * S / N; Tp += S * S / V
        infl = [(pp[a][0] + 2 * pp[a][1]) / pp[a][0] for a in range(1, 7)]
        print(f"  {name:15s} range from {rng[1]:.0e}: inflation a=1..6 " + " ".join(f"{x:.2f}" for x in infl) + f" | T_naive {Tn:.1f}, T_pred {Tp:.1f} (6 dof)")
