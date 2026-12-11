"""Local factors from the ORIGINAL pattern D={0,d}, d=2*delta, shift 2h', at odd p (and p=2), vs (rs:local),(rs:gp)."""
from fractions import Fraction as Fr
from core import nu, local_paper, odd_primes_upto
bad = 0
for delta in range(1, 211):
    d = 2*delta
    for p in odd_primes_upto(60):
        G, a, b = local_paper(p, delta)
        for hp in range(0, p):
            h = 2*hp
            true = (1 - Fr(nu(p, [0, d, h, h+d]), p))/(1 - Fr(nu(p, [0, d]), p))**2
            paper = G*(1 + a*(hp % p == 0) + b*((hp-delta) % p == 0) + b*((hp+delta) % p == 0))
            bad += (true != paper)
    for h in range(0, 4):   # p = 2
        true2 = (1 - Fr(nu(2, [0, d, h, h+d]), 2))/(1 - Fr(nu(2, [0, d]), 2))**2
        bad += (true2 != (2 if h % 2 == 0 else 0))
print("mismatches:", bad)
# p=3, 3 !| delta: the 'generic' value G_3=-3 is never attained
print("values of g_3 (delta=1):", [str((1 - Fr(nu(3, [0, 1, h, h+1]), 3))/(1 - Fr(2, 3))**2) for h in range(3)])
