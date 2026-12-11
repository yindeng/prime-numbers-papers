"""Exp 301, POST HOC: (1) n + rev(n) conditioned on Omega(n) after removing its global mean; (2) the Beatty conditioned
values from hunt301 (2 <= n <= 1e9) and fresh301 (1e9 < n <= 3e9) pooled.  Usage: python3 posthoc301.py > posthoc301_out.txt"""
import math, re
F = {}
for l in open('hunt301_1e9.txt'):
    m = re.match(r'F (\d) "([^"]*)" (.*)', l)
    if m: F[int(m[1])] = [int(x) for x in m[3].split()]
v = F[4]; N = 10 ** 9 - 1; S = v[0]; mean = S / N
z = [(v[3 + 3*(a-1)] - mean * v[4 + 3*(a-1)]) / math.sqrt(v[4 + 3*(a-1)]) for a in range(1, 7)]
print(f"n+rev(n): global mean of lambda {mean:+.5f} ({S/math.sqrt(N):+.1f} sigma); conditioned z_a after removing it: " + " ".join(f"{x:+.2f}" for x in z))
G = {}
for l in open('fresh301_out.txt'):
    if l.startswith('G '): t = list(map(int, l.split()[1:])); G[t[0]] = t[1:]
for f, name in ((0, 'floor(n sqrt2)'), (1, 'floor(n pi)')):
    v = F[f]; z1 = [v[3 + 3*(a-1)] / math.sqrt(v[4 + 3*(a-1)]) for a in range(1, 7)]
    g = G[f]; z2 = [g[2 + 2*(a-1)] / math.sqrt(g[3 + 2*(a-1)]) for a in range(1, 7)]
    chi = sum(x * x for x in z1 + z2)
    print(f"{name}: z_a [2,1e9] " + " ".join(f"{x:+.2f}" for x in z1) + " | (1e9,3e9] " + " ".join(f"{x:+.2f}" for x in z2) + f" | chi2 {chi:.1f} on 12 (rms {math.sqrt(chi/12):.2f})")
