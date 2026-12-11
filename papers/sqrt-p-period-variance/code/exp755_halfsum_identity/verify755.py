"""Exp 755: verify the exp-754 half-sum identity and its proof ingredients (pred755 P1-P5).

CF of sqrt(p): P_0=0, Q_0=1, a_0=floor(sqrt p); P_{i+1}=a_i Q_i - P_i, Q_{i+1}=(p-P_{i+1}^2)/Q_i,
a_{i+1}=floor((a_0+P_{i+1})/Q_{i+1}); period ends at the step where (a_i,Q_i)=(2a_0,1).
Complete quotient alpha_i=(P_i+sqrt p)/Q_i, g_i=log alpha_i, sum_{i=1}^{l} g_i = log eps.

Proven facts checked here (all exact):
  P1 reflection:  Q_i = Q_{l-i} (0<i<l),  P_i = P_{l+1-i} (0<i<=l).
  P2 even l:      SL - SR = -log Q_{l/2}  (telescoping: SR reindexed by i->l+1-k uses
                  P_{l+1-k}=P_k, Q_{l+1-k}=Q_{k-1}, so SL-SR = sum log(Q_{k-1}/Q_k) = -log Q_{l/2}).
  P3 even l:      central norm Q_{l/2} = 2 for prime p  (Mollin central-norm theorem) -> -ln 2.
  P4 odd l:       SL - SR = -log(P_{(l+1)/2}+sqrt p)  (central numerator), non-constant.
  P5 parity:      even period <=> p = 3 mod 4 <=> N(eps)=+1.
Usage: python3 verify755.py [PMAX]   (default 60000)
"""
import sys, math

def cf(p):
    a0 = math.isqrt(p)
    P = [0]; Q = [1]; A = [a0]
    while True:
        Pn = A[-1] * Q[-1] - P[-1]
        Qn = (p - Pn * Pn) // Q[-1]
        An = (a0 + Pn) // Qn
        P.append(Pn); Q.append(Qn); A.append(An)
        if An == 2 * a0 and Qn == 1:
            break
    return a0, P, Q, A, len(A) - 1   # l = index of the terminal 2a0 step

def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    i = 3
    while i * i <= n:
        if n % i == 0: return False
        i += 2
    return True

PMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 60000
ne = no = 0
f1 = f2 = f3 = f4 = f5 = 0
max2 = max4 = 0.0
oddvals = []
for p in range(3, PMAX):
    if not is_prime(p): continue
    a0, P, Q, A, l = cf(p)
    sp = math.sqrt(p)
    g = [math.log((P[i] + sp) / Q[i]) for i in range(1, l + 1)]
    m = l // 2
    SL = sum(g[:m]); SR = sum(g[m:]); d = SL - SR
    # P1 reflection
    if not (all(Q[i] == Q[l - i] for i in range(1, l)) and all(P[i] == P[l + 1 - i] for i in range(1, l + 1))):
        f1 += 1
    if l % 2 == 0:
        ne += 1
        if abs(d - (-math.log(Q[m]))) > 1e-10: f2 += 1
        max2 = max(max2, abs(d - (-math.log(Q[m]))))
        if Q[m] != 2: f3 += 1
        if p % 4 != 3: f5 += 1
    else:
        no += 1
        mid = (l + 1) // 2
        pred = -math.log(P[mid] + sp)
        if abs(d - pred) > 1e-10: f4 += 1
        max4 = max(max4, abs(d - pred))
        oddvals.append(-d)   # = log(P_mid+sqrt p)
        if p % 4 != 1: f5 += 1

import statistics as st
print(f"primes 3<p<{PMAX}: even-l {ne}, odd-l {no}")
print(f"P1 reflection identities .......... exceptions: {f1}")
print(f"P2 even: SL-SR = -log Q_(l/2) ...... exceptions: {f2}  (max abs err {max2:.1e})")
print(f"P3 even: central norm Q_(l/2) = 2 .. exceptions: {f3}   => SL-SR = -ln2 = {-math.log(2):.9f}")
print(f"P4 odd:  SL-SR = -log(P_mid+sqrt p)  exceptions: {f4}  (max abs err {max4:.1e})")
print(f"         odd -(SL-SR)=log(P_mid+vp): mean {st.mean(oddvals):.4f} sd {st.pstdev(oddvals):.4f} "
      f"(non-constant: this breaks rho=1)")
print(f"P5 even<=>p=3mod4, odd<=>p=1mod4 ... exceptions: {f5}")
print("ALL PASS" if f1 == f2 == f3 == f4 == f5 == 0 else "FAIL")
