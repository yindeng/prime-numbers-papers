"""Exp 273: window term by averaging the exact rule over random P (validation of the analytic form).
For P = q m + j near x0 = P/q, n in the window, a = (N - R)/(2q^3) + k exactly (verified). For p | P:
  p odd, p not dividing 2q: p | a  iff  p | (2q^3 k - R);
  p = 2 (q odd):            a = V2 (mod 2), V2 = floor(R2/(2q^3)) + k, R2 = N mod 4q^3.
Band measure for k: 2 sqrt(8/3) (sqrt(k+1-f) - sqrt(max(k-f,0))), f = frac(R/(2q^3)) (units sqrt m).
Average over random P (coprime to q) and n mod 4q (enough for R2); primes p <= PMAX dividing P.
Usage: python3 wterm273mc.py q PMAX samples"""
import math, random, sys
q, PMAX, S = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
random.seed(273)
PR = [p for p in range(2, PMAX + 1) if all(p % d for d in range(2, int(p ** .5) + 1))]
Q = 2 * q ** 3
nwin = 1 if q == 2 else sum(1 for j in range(1, q + 1) if math.gcd(j, q) == 1)
KMAX = 400
acc = 0.0
for _ in range(S):
    while True:
        P = random.randrange(10 ** 12, 10 ** 13)
        if math.gcd(P, q) == 1:
            break
    ps = [p for p in PR if P % p == 0]
    nn = random.randrange(4 * q)
    N = P * (3 * q * q * nn - P * P)
    R = N % Q; f = R / Q; R2 = N % (2 * Q)
    s = 0.0
    for k in range(KMAX):
        L = math.sqrt(k + 1 - f) - math.sqrt(max(k - f, 0.0))
        lam = 1.0
        for p in ps:
            if p == 2 and q % 2:
                V = R2 // Q + k
                if V % 2 == 0: lam = 0.0; break
            elif (2 * q) % p:
                if (Q * k - R) % p == 0: lam = 0.0; break
            else:
                continue
            lam /= (1 - 1 / p)
        s += L * (lam - 1)
    acc += s
print(f"q={q} PMAX={PMAX}: window term = {nwin * 2 * math.sqrt(8/3) * acc / S:+.4f} (units sqrt m)  [{S} samples]")
