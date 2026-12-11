"""Referee R4: numerical test of Lemma mw:lem:np (sparsity of 'nearly prime' integers).
For z odd squarefree in [Z,2Z) (delta = 1), |b(z)| = prod_{p|z} 1/|p-4|.
(1) structural claim: z has no divisor in [Y, z/Y]  <=>  z = m' p, p prime, m' < Y   (given z >= Y^3; '<=' needs p > z/Y)
(2) weighted count  S(Z,Y) = sum |b(z)|  over such z;  report S * ln Z / ln Y  (the lemma: <= c)."""
import numpy as np, math, sys
def spf_sieve(n):
    spf = np.zeros(n+1, dtype=np.int32)
    for i in range(2, int(n**0.5)+1):
        if spf[i] == 0:
            sl = spf[i*i::i]; sl[sl == 0] = i
    idx = np.nonzero(spf == 0)[0]; spf[idx] = idx
    return spf
def factor(z, spf):
    f = []
    while z > 1:
        p = int(spf[z]); f.append(p); z //= p
    return f
def test(Z, Y, spf, full_check=False):
    S = 0.0; tot = 0.0; cnt = 0; mism = 0
    for z in range(Z | 1, 2*Z, 2):
        f = factor(z, spf)
        if len(set(f)) < len(f): continue
        b = 1.0
        for p in f: b /= abs(p-4)
        tot += b
        P = f[-1]                      # largest prime (spf gives increasing order)
        cand = (P > z / Y)             # z = m' P with m' = z/P < Y
        if full_check:
            divs = [1]
            for p in f: divs += [d*p for d in divs]
            has = any(Y <= d <= z / Y for d in divs)
            if has == cand: mism += 1
        if cand: S += b; cnt += 1
    return S, tot, cnt, mism
N = 2*10**6 if len(sys.argv) < 2 else int(sys.argv[1])
spf = spf_sieve(2*N)
print("   Z        Y    #nearly-prime   sum|b| nearly prime   sum|b| all   S*lnZ/lnY   S*lnZ/ln(3Y)   mismatches(structure)")
for Z in [10**4, 10**5, 10**6, N]:
    for Y in [2, 4, 10, 30, 100]:
        if Z < Y**3: continue
        S, tot, cnt, mism = test(Z, Y, spf, full_check=(Z <= 10**5))
        print("%8d %5d %12d %18.5f %14.5f %12.3f %12.3f %8s" % (Z, Y, cnt, S, tot, S*math.log(Z)/math.log(Y), S*math.log(Z)/math.log(3*Y), mism if Z <= 10**5 else "-"))
