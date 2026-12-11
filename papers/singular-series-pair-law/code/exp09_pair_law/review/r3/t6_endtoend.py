# End-to-end check of the chain used in the proof of Proposition m3:prop, for toy parameters
# (the identities are exact for any H, L-, L+, Z0, y > H L+):
#   (A) Sigma_+ = sum_{t in I_+} alpha(t) (E(c;Q) - A_+(t))           [definitions of setup.tex / easy.tex]
#   (B) = sum_{d1} a(d1) sum_{u,v,e3; q<=Z0} b b b sum_{e2} b(e2) sum_{0<|j|<=J} g_j(Q) e(j delta/Q)
#           [ e(j a2 e2bar/q) - c_q(j)/phi(q) ]   + O(tail)          [mn:quad, mn:lem:phase, m3:lem:mean]
#   (C) for each j: inner e2-sum = sum_{(m,q)=1} k(m) sum_{n, (n,q)=1} (1/n) (...)_{e2 = nm}   [mn:lem:k (ii)]
# and the same for Sigma_0 with the split u >= v / u < v and inner variable u (resp. v), o = r v.
import sys
from common import *

def binf(e_, delta):
    if e_ % 2 == 0:
        return 0.0
    f = factor(e_)
    if any(x > 1 for x in f.values()):
        return 0.0
    r = 1.0
    for p in f:
        if delta % p == 0:
            return 0.0
        r *= 1.0 / (p - 4)
    return r


def k_fn(m, delta):
    r = 1.0
    for q, ex in factor(m).items():
        bq = binf(q, delta)
        if ex == 1:
            r *= bq - 1.0 / q
        elif ex == 2:
            r *= -bq / q
        else:
            return 0.0
    return r


def A_def(bullet, d1, es, e2, e3, delta, H):
    if bullet == 0:
        n, r, x = d1 * es, e2 * e3, 0
    elif bullet == 1:
        n, r, x = d1 * e2, es * e3, delta
    else:
        n, r, x = d1 * e3, es * e2, -delta
    return sum(mu(f) * E_fn(x, n * f, H) for f in divisors(r)) / phi(r)


def run(delta, H, Lm, Lp, Z0, J):
    X = int(H * Lp)
    y = X + 5
    sq = [n for n in range(1, X + 1) if is_sqfree_odd(n)]
    Ep = [n for n in sq if gcd(n, delta) == 1]
    bE = {n: binf(n, delta) for n in Ep}
    aE = {n: float(a_of(n, delta)) for n in sq}
    kk = {m: k_fn(m, delta) for m in range(1, X + 1)}
    d1s = [d for d in divisors(delta) if is_sqfree_odd(d)]
    # ---------- (A): direct sums over triples ----------
    SA = {0: 0.0, 1: 0.0, 2: 0.0}
    nI = {0: 0, 1: 0, 2: 0}
    absalpha = {0: 0.0, 1: 0.0, 2: 0.0}
    for e1 in sq:
        for e2 in Ep:
            if e1 * e2 > X:
                break
            if gcd(e1, e2) != 1:
                continue
            for e3 in Ep:
                Q = e1 * e2 * e3
                if Q > X:
                    break
                if gcd(e3, e1 * e2) != 1 or not (H / Lm < Q):
                    continue
                d1 = gcd(e1, delta)
                es = e1 // d1
                al = aE[e1] * bE[e2] * bE[e3]
                c, _ = crt([(0, e1), (delta % e2, e2), ((-delta) % e3, e3)])
                Ec = E_fn(c, Q, H)
                for bullet, rb in ((0, e2 * e3), (1, es * e3), (2, es * e2)):
                    if rb <= Z0:
                        SA[bullet] += al * (Ec - A_def(bullet, d1, es, e2, e3, delta, H))
                        nI[bullet] += 1
                        absalpha[bullet] += abs(al)
    # ---------- (B),(C) for Sigma_+ ----------
    js = [j for j in range(-J, J + 1) if j]
    SB = 0.0
    SC = 0.0
    maxBC = 0.0
    for d1 in d1s:
        for u in Ep:
            if u > Z0:
                break
            for v in Ep:
                if u * v > Z0:
                    break
                if gcd(u, v) != 1:
                    continue
                for e3 in Ep:
                    q = u * v * e3
                    if q > Z0:
                        break
                    if gcd(e3, u * v) != 1:
                        continue
                    wgt = aE[d1] * bE[u] * bE[v] * bE[e3]
                    a2, _ = crt([((-(delta // d1)) % (u * v), u * v),
                                 ((-2 * delta * pow(d1, -1, e3)) % e3 if e3 > 1 else 0, e3)])
                    Z1, Z2 = H / (Lm * d1 * q), H * Lp / (d1 * q)

                    def term(z, j):
                        Q = d1 * q * z
                        inv = pow(z, -1, q) if q > 1 else 0
                        return gj(j, Q, H) * e(j * delta / Q) * (e(j * a2 * inv / q) - ramanujan(q, j) / phi(q))

                    for j in js:
                        B = sum(bE[e2] * term(e2, j) for e2 in Ep if Z1 < e2 <= Z2 and gcd(e2, q) == 1)
                        C = 0.0
                        for m in range(1, int(Z2) + 1):
                            if gcd(m, q) != 1 or kk[m] == 0.0:
                                continue
                            n = int(Z1 // m) + 1  # n > Z1/m
                            while n * m <= Z2:
                                if n * m > Z1 and gcd(n, q) == 1:
                                    C += kk[m] / n * term(n * m, j)
                                n += 1
                        maxBC = max(maxBC, abs(B - C))
                        SB += wgt * B
                        SC += wgt * C
    tail = 4 * Lp / (pi ** 2 * J) * absalpha[1]
    print(f"delta={delta} H={H} L-={Lm} L+={Lp} Z0={Z0} J={J}: |I_0|,|I_+|,|I_-| = {nI[0]},{nI[1]},{nI[2]}")
    print(f"   Sigma_+ direct (A) = {SA[1]:+.8f}   via phases (B) = {SB.real:+.8f} (imag {SB.imag:.1e})"
          f"   |A-B| = {abs(SA[1]-SB):.2e} <= tail bound {tail:.2e} ;  max_j |B_j - C_j| = {maxBC:.2e}")
    assert abs(SA[1] - SB) <= tail and maxBC < 1e-10
    # ---------- Sigma_0 with the split u >= v ----------
    SB0 = 0.0
    maxBC = 0.0
    for d1 in d1s:
        for e2 in Ep:
            if e2 > Z0:
                break
            for e3 in Ep:
                r = e2 * e3
                if r > Z0:
                    break
                if gcd(e2, e3) != 1:
                    continue
                for vv in Ep:  # the fixed one of u,v ("v" in the paper); the inner one is "u" >= v (or > v)
                    if vv * vv * d1 * r > X or gcd(vv, r) != 1:
                        if vv * vv * d1 * r > X:
                            break
                        continue
                    wgt = aE[d1] * bE[e2] * bE[e3] * bE[vv]
                    idv2 = pow(d1 * vv, -1, e2) if e2 > 1 else 0
                    idv3 = pow(d1 * vv, -1, e3) if e3 > 1 else 0
                    a1, _ = crt([((delta * idv2) % e2 if e2 > 1 else 0, e2), ((-delta * idv3) % e3 if e3 > 1 else 0, e3)])
                    Z1, Z2 = H / (Lm * d1 * r * vv), H * Lp / (d1 * r * vv)
                    o = r * vv

                    def term(z, j):
                        Q = d1 * r * vv * z
                        inv = pow(z, -1, r) if r > 1 else 0
                        return gj(j, Q, H) * (e(j * a1 * inv / r) - ramanujan(r, j) / phi(r))

                    for strict in (False, True):  # u >= v  (paper's first half) and the mirrored half v' > u'
                        lowok = (lambda z: z > vv) if strict else (lambda z: z >= vv)
                        for j in js:
                            B = sum(bE[z] * term(z, j) for z in Ep if Z1 < z <= Z2 and lowok(z) and gcd(z, o) == 1)
                            C = 0.0
                            for m in range(1, int(Z2) + 1):
                                if gcd(m, o) != 1 or kk[m] == 0.0:
                                    continue
                                n = 1
                                while n * m <= Z2:
                                    if n * m > Z1 and lowok(n * m) and gcd(n, o) == 1:
                                        C += kk[m] / n * term(n * m, j)
                                    n += 1
                            maxBC = max(maxBC, abs(B - C))
                            SB0 += wgt * B
    tail = 4 * Lp / (pi ** 2 * J) * absalpha[0]
    print(f"   Sigma_0 direct (A) = {SA[0]:+.8f}   via phases+split (B) = {SB0.real:+.8f}"
          f"   |A-B| = {abs(SA[0]-SB0):.2e} <= tail bound {tail:.2e} ;  max_j |B_j - C_j| = {maxBC:.2e}")
    assert abs(SA[0] - SB0) <= tail and maxBC < 1e-10


run(1, 30.0, 2.0, 3.0, 4.0, 40)
run(3, 41.5, 3.0, 2.5, 6.0, 40)
run(15, 60.0, 4.0, 2.0, 8.0, 30)
run(2, 37.3, 2.0, 4.0, 5.5, 30)
print("end-to-end OK")
# larger Z0 so that q = u v e3 has two or three non-trivial factors (disjointness of the I's is not needed here)
run(1, 50.0, 2.0, 2.0, 40.0, 20)
run(7, 45.0, 3.0, 2.0, 36.0, 20)
run(5, 80.0, 2.0, 3.0, 110.0, 12)
print("end-to-end (large Z0) OK")
