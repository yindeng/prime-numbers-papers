"""Certified evaluation of the constants of Proposition md:prop:poly / Remark md:rem:num
(condensed H1 manuscript), in ball arithmetic (Arb, via python-flint).

Every printed value is an Arb ball [mid +/- rad]; the true value lies in the ball.  Rigour:
  * finite sums and products over primes p <= N are evaluated in ball arithmetic;
  * each tail over p > N is a function g(p) expanded in x = 1/p, g = sum_{k>=2} c_k x^k with exact
    rational c_k and |c_k| <= r^k; the first K terms become sum_k c_k * T_j(k), where
    T_j(k) = sum_{p>N} (ln p)^j p^-k (j = 0, 1, 2) is evaluated exactly through
    T_0(k) = sum_n mu(n)/n L(nk), T_1(k) = -sum_n mu(n) L'(nk), T_2(k) = sum_n mu(n) n L''(nk),
    L(s) = ln zeta(s) + sum_{p<=N} ln(1-p^-s) = sum_{p>N} -ln(1-p^-s)  (zeta and its derivatives from Arb);
  * the Moebius series is cut at n0 with a bound on the rest, and the x-expansion at K with the bound
    sum_{p>N} (ln p)^j sum_{k>K} (r/p)^k <= sum_{n>N} n * (r/n)^(K+1) / (1 - r/N)   (ln^2 n <= n for all n >= 1);
    both bounds are added to the ball radius.
Usage: python3 certified_constants.py [N K]  (default N = 1000, K = 45; under a second)."""
from fractions import Fraction as Fr
import sys
from flint import arb, acb, acb_series, ctx
ctx.prec = 400
N, K = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (1000, 45)
def primes(n):
    s = [True]*(n+1); s[0] = s[1] = False
    for i in range(2, int(n**.5)+1):
        if s[i]: s[i*i::i] = [False]*len(s[i*i::i])
    return [i for i in range(n+1) if s[i]]
PR = primes(N)
def mobius(n):
    m, r, p = n, 1, 2
    while p*p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0: return 0
            r = -r
        p += 1
    return -r if m > 1 else r
def fr(q): return arb(q.numerator)/q.denominator
def widen(x, e):  # add a rigorous error bound e >= 0 to ball x
    return x + arb(0, e)

# L^{(j)}(s), j = 0, 1, 2, for real s >= 2
def L(s, j):
    z = acb_series([s, 1], prec=3).zeta()
    c = [z.coeffs()[i].real for i in range(3)]          # zeta, zeta', zeta''/2
    z0, z1, z2 = c[0], c[1], 2*c[2]
    if j == 0:
        v = z0.log()
        for p in PR: v += (1 - arb(p)**(-s)).log()
    elif j == 1:
        v = z1/z0
        for p in PR: v += arb(p).log()/(arb(p)**s - 1)
    else:
        v = (z2*z0 - z1*z1)/(z0*z0)
        for p in PR:
            q = arb(p)**s; v -= arb(p).log()**2*q/(q-1)**2
    return v
# |L^{(j)}(s)| <= 2 sum_{n>N} n^{1-s} <= 2 N^{2-s}/(s-2) for s > 2 (ln^j p <= p; m>=2 terms absorbed by the 2)
def Lbound(s): return 2*arb(N)**(2-s)/(s-2)

def T(k, j):
    n0 = max(2, 40//k + 2)
    v = arb(0)
    for n in range(1, n0+1):
        mu = mobius(n)
        if mu == 0: continue
        if j == 0: v += arb(mu)/n*L(n*k, 0)
        elif j == 1: v -= mu*L(n*k, 1)
        else: v += mu*n*L(n*k, 2)
    # rest: sum_{n>n0} n^j |L^{(j)}(nk)|; terms fall by a factor < 1/2, so <= 2 * first term
    rest = 2*arb(n0+1)**2*Lbound((n0+1)*k)
    return widen(v, rest.upper())

Tcache = {}
def Tc(k, j):
    if (k, j) not in Tcache: Tcache[(k, j)] = T(k, j)
    return Tcache[(k, j)]

def tail(coef, r, j):
    """sum_{p>N} (ln p)^j g(p), g = sum_k coef(k) p^-k, |coef(k)| <= r^k."""
    v = arb(0)
    for k in range(2, K+1): v += fr(coef(k))*Tc(k, j)
    # truncation: sum_{n>N} n*(r/n)^(K+1)/(1-r/N) <= r^(K+1) N^(1-K)/(K-1) /(1-r/N)
    e = arb(r)**(K+1)*arb(N)**(1-K)/(K-1)/(1-arb(r)/N)
    return widen(v, e.upper())

# coefficients in x = 1/p
cC2  = lambda k: Fr(2 - 2**k, k)                     # ln(1-1/(p-1)^2) = ln(1-2x) - 2 ln(1-x)
cPi  = lambda k: Fr(-1 - 3**k + 2**(k+1), k)         # ln(1-1/(p-2)^2) = ln(1-x)+ln(1-3x)-2ln(1-2x)
cLam = lambda k: Fr(3**(k-1) - 1, 2)                 # 1/((p-1)(p-3)) = x^2/((1-x)(1-3x))
cA   = lambda k: Fr(k - 1)                           # 1/(p-1)^2 = x^2/(1-x)^2

lnC2 = tail(cC2, 2, 0);  lnPi2 = tail(cPi, 3, 0)
lam2 = tail(cLam, 3, 1); A = tail(cA, 2, 2)
for p in PR:
    P = arb(p); lp = P.log()
    if p >= 3: lnC2 += (1 - 1/(P-1)**2).log()
    if p >= 5: lnPi2 += (1 - 1/(P-2)**2).log(); lam2 += lp/((P-1)*(P-3))
    A += lp**2/(P-1)**2
C2, Pi2 = lnC2.exp(), lnPi2.exp()

g = arb.const_euler(); pi = arb.pi(); l2pi = (2*pi).log()
g1 = acb.stieltjes(1).real                          # gamma_* of the paper
zs = acb_series([0, 1], prec=3).zeta(); zpp0 = 2*zs.coeffs()[2].real
zpp0_closed = g1 + g**2/2 - pi**2/24 - l2pi**2/2

def consts(d):
    pd = [p for p in PR if d % p == 0]; assert all(p < N for p in pd)
    S = 2*C2
    for p in pd:
        if p > 2: S *= arb(p-1)/(p-2)
    e = sum((arb(p).log()/(p-1) for p in pd), arb(0))
    f = sum((arb(p+2)*arb(p).log()**2/(2*arb(p-1)**2) for p in pd), arb(0))
    f += 3*(A - sum((arb(p).log()**2/arb(p-1)**2 for p in pd), arb(0)))
    Pi, lam = Pi2, lam2
    for p in pd:
        if p >= 5: Pi /= (1 - 1/arb(p-2)**2); lam -= arb(p).log()/(arb(p-1)*(p-3))
    a = [l2pi, 2*g, arb(-1), e]
    s2 = sum((a[i]*a[j] for i in range(4) for j in range(i+1, 4)), arb(0))
    K0 = 1 - zpp0 + g**2 - 2*g1 + e**2/2 - f + s2
    c = 2*g + l2pi - 1 + e + (2*S*Pi if d % 3 == 0 else 0)
    KD = K0 + 2*S*Pi*((g + l2pi - 1 + lam) if d % 3 == 0 else arb(3).log())
    return S, c, KD, K0

def show(x, digits=20): return x.str(digits, radius=True)
if __name__ == "__main__":
    print("N = %d, K = %d, precision %d bits" % (N, K, ctx.prec))
    for name, x in [("C2", C2), ("Pi_2", Pi2), ("lambda_2", lam2), ("sum_p ln^2p/(p-1)^2", A),
                    ("gamma_1 (Stieltjes)", g1), ("zeta''(0) (Arb)", zpp0), ("zeta''(0) closed form", zpp0_closed)]:
        print("%-24s %s" % (name, show(x, 20)))
    assert (zpp0 - zpp0_closed).contains(0)
    paper = {2: ("1.32032363", "2.68545558", "2.93767436"), 4: ("1.32032363", "2.68545558", "2.93767436"),
             6: ("2.64064726", "7.56437990", "10.19999140"), 10: ("1.76043151", "3.08781505", "5.20733580"),
             30: ("3.52086302", "10.13154846", "14.12684547")}
    print("\n d   quantity  certified ball                                   paper (Remark md:rem:num)  digits agree")
    for d in (2, 4, 6, 10, 30):
        S, c, KD, K0 = consts(d)
        for nm, x, pv in [("S(D)", S, paper[d][0]), ("c_D", c, paper[d][1]), ("K_D", KD, paper[d][2])]:
            dec = len(pv.split(".")[1])
            # the paper's value is rounded to 'dec' decimals: certified iff |x - pv| <= 10^-dec / 2 for the whole ball
            ok = abs(x - arb(pv)) <= arb(10)**(-dec)/2
            print("%3d   %-5s  %-40s %-14s %s" % (d, nm, show(x), pv, "yes" if ok else "NO"))
        if d == 2: print("%3d   %-5s  %s" % (d, "K_0", show(K0)))
