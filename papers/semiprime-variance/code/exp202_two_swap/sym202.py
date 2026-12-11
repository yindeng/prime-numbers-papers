"""Exp 202: for integer k, is Bettin-Conrey's r-swap polynomial the r-coordinate inclusion-exclusion term of the
z = k Thoma law?  Symbolic (sympy, exact rationals).

Bettin-Conrey (arXiv:2002.09466), Thm 2 and the definition before Prop. 3:
  gamma_k(alpha) = (1/k^2!) sum_{0 <= r < alpha} C(k, r) P'_{r,k}(alpha),
  P_{r,k}(alpha) = 1/((2 pi i)^k k!) oint (sum_j w_j + alpha)^{k^2} prod_{i != j} (w_i - w_j) prod_i w_i^{-k} (w_i + 1)^{-k} dw,
  contours: circles of radius 1/2 about -1 for i <= r, about 0 for i > r  (r = number of swapped shifts).
KRRR (arXiv:1504.07804): gamma_k(alpha) = 1/(k! G(1+k)^2) int_{[0,1]^k} delta(sum w - alpha) prod_{i<j} (w_i - w_j)^2 dw,
  and F_k(s) = P(alpha_1 <= s) for the z = k Thoma law (density prop. to prod_{i<j}(w_i - w_j)^2 on the simplex sum w = 1,
  Gorodetsky-Rodgers Prop. 1.6 / Remark 5) equals (k^2-1)! alpha^{-(k^2-1)} gamma_k(alpha) with s = 1/alpha.
Scaling w = alpha v in KRRR's integral turns the constraints w_i <= 1 into v_i <= s; inclusion-exclusion over which v_i
exceed s gives  gamma_k(alpha) = alpha^{k^2-1}/(k^2-1)! sum_r (-1)^r C(k, r) Pi_k(r; s),
  Pi_k(r; s) = P(v_1, ..., v_r > s) under the Vandermonde-squared simplex law  (= E[binom(N_s, r)] / C(k, r)).
Claim tested here, term by term in r (C(k, r) cancels):
  (I)   P'_{r,k}(alpha) = (-1)^r k^2 alpha^{k^2-1} Pi_k(r; 1/alpha)   for alpha > r   (P' = d/d alpha),
  (II)  the sum over r < alpha reproduces KRRR's printed gamma_2, gamma_3,
  (III) P_{r,k} has a zero of order (k-r)^2 + r^2 at alpha = r (Bettin-Conrey Prop. 3), i.e. the r-term of the variance
        vanishes at theta = 1 - 1/r to order (k-r)^2 + r^2 - 1.
usage: python3 sym202.py [kmax]   (k = 2..kmax; k = 4 takes minutes)
"""
import sys, os, itertools, time
import sympy as sp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line

al, s = sp.symbols('alpha s', positive=True)


def P_rk(r, k):
    """Bettin-Conrey's P_{r,k}(alpha) by iterated residues (poles of order k at -1 for i <= r, at 0 for i > r).
    Residue at w_i = c_i of order k = coefficient of u_i^(k-1) after w_i = c_i + u_i: the factor (w_i - c_i)^{-k} is u_i^{-k}
    and the other factor (w_i - c_i')^{-k} (c_i' = the other pole, |c_i - c_i'| = 1) is expanded as a power series in u_i,
    truncated at u_i^(k-1).  Pure polynomial arithmetic (exact rationals); same quantity as sympy.residue, much faster."""
    u = sp.symbols(f'u1:{k + 1}')
    c = [-1 if i < r else 0 for i in range(k)]
    w = [c[i] + u[i] for i in range(k)]
    gens = list(u) + [al]
    f = sp.Poly((sum(w) + al) ** (k * k), *gens)
    for i in range(k):
        for j in range(k):
            if i != j:
                f *= sp.Poly(w[i] - w[j], *gens)
    for i in range(k):
        d = c[i] - (0 if c[i] == -1 else -1)          # w_i - c' = d + u_i with c' the other pole, d = +-1
        ser = sum(sp.binomial(-k, m) * sp.Integer(d) ** (-k - m) * u[i] ** m for m in range(k))      # truncated series of (d + u_i)^{-k}
        f = f * sp.Poly(ser, *gens)
        f = sp.Poly({m: cf for m, cf in f.terms() if m[i] <= k - 1}, *gens)              # higher powers of u_i cannot contribute
    res = sp.Integer(0)
    for m, cf in f.terms():                              # residue in each u_i: coefficient of prod u_i^(k-1)
        if all(m[i] == k - 1 for i in range(k)):
            res += cf * al ** m[k]
    return sp.expand(res / sp.factorial(k))


def Pi_k(r, k):
    """Pi_k(r; s) = P(v_1..v_r > s) under density prop. to prod_{i<j}(v_i - v_j)^2 on {v >= 0, sum v = 1}, as a polynomial
    in s (valid for s < 1/r).  Substitute v_i = s + x_i (i <= r), v_j = x_j (j > r): x on the simplex sum x = L = 1 - r s;
    Dirichlet monomial integrals  int prod x_i^{a_i} = L^{sum a + k - 1} prod a_i! / (sum a + k - 1)!."""
    x = sp.symbols(f'x1:{k + 1}')
    v = [s + x[i] if i < r else x[i] for i in range(k)]
    vand = sp.Integer(1)
    for i in range(k):
        for j in range(i + 1, k):
            vand *= (v[i] - v[j]) ** 2
    poly = sp.Poly(sp.expand(vand), *x)
    L = 1 - r * s
    tot = sp.Integer(0)
    for mon, coef in poly.terms():
        a = sum(mon)
        tot += coef * L ** (a + k - 1) * sp.prod([sp.factorial(m) for m in mon]) / sp.factorial(a + k - 1)
    norm = sp.Integer(0)                           # same with r = 0, s = 0: int over the unit simplex
    poly0 = sp.Poly(sp.expand(sp.prod([(x[i] - x[j]) ** 2 for i in range(k) for j in range(i + 1, k)])), *x)
    for mon, coef in poly0.terms():
        a = sum(mon)
        norm += coef * sp.prod([sp.factorial(m) for m in mon]) / sp.factorial(a + k - 1)
    return sp.expand(tot / norm)


def gamma3_krrr(c):
    """KRRR's printed gamma_3 (Thm 1.6 example), pieces on (0,1), (1,2), (2,3)."""
    return [c ** 8 / sp.factorial(8),
            (-2 * c ** 8 + 24 * c ** 7 - 252 * c ** 6 + 1512 * c ** 5 - 4830 * c ** 4 + 8568 * c ** 3 - 8484 * c ** 2 + 4392 * c - 927) / sp.factorial(8),
            (3 - c) ** 8 / sp.factorial(8)]


if __name__ == '__main__':
    print(provenance_line())
    kmax = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    allok = True
    for k in range(2, kmax + 1):
        t0 = time.time()
        print(f'\n== k = {k}')
        Ps = [P_rk(r, k) for r in range(k + 1)]
        for r in range(k + 1):
            lhs = sp.expand(sp.diff(Ps[r], al))
            rhs = sp.expand((-1) ** r * k * k * al ** (k * k - 1) * Pi_k(r, k).subs(s, 1 / al))
            ok = sp.simplify(lhs - rhs) == 0
            allok &= ok
            # zero order of P_{r,k} at alpha = r
            z = Ps[r]; order = 0
            while order < 100 and sp.expand(z.subs(al, r)) == 0:
                z = sp.diff(z, al); order += 1
            print(f'  r = {r}: (I) P\'_{{r,k}} = (-1)^r k^2 alpha^(k^2-1) Pi_k(r; 1/alpha): {"PASS" if ok else "FAIL"};'
                  f'  P_{{r,k}}(alpha) = {sp.factor(Ps[r])};  zero order at alpha = r: {order} (Prop. 3: >= {(k - r) ** 2 + r ** 2})')
        # (II) the sum over r < alpha against KRRR: gamma_k on (j, j+1) = sum_{r <= j} C(k,r) P'_{r,k} / k^2!
        for j in range(k):
            g = sp.expand(sum(sp.binomial(k, r) * sp.diff(Ps[r], al) for r in range(j + 1)) / sp.factorial(k * k))
            ref = None
            if k == 2: ref = [al ** 3 / 6, (2 - al) ** 3 / 6][j]
            if k == 3: ref = gamma3_krrr(al)[j]
            if ref is not None:
                ok = sp.expand(g - ref) == 0; allok &= ok
                print(f'  (II) gamma_{k} on ({j},{j + 1}): {sp.factor(g)}  vs KRRR: {"PASS" if ok else "FAIL"}')
            else:
                print(f'  (II) gamma_{k} on ({j},{j + 1}): {sp.factor(g)}  (no printed reference)')
        print(f'  ({time.time() - t0:.0f} s)')
    print('\nALL PASS' if allok else '\nSOME FAIL')
