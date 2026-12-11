# Truncation lemma mn:lem:trunc.  R^{(y)}(H) from the definition (rs:R); proxy for R(H): y' = 4*10^5
# (plus the exact tail factors T, T_x beyond y' estimated by the Euler-product tail, negligible here).
# Checks: (1) the rewriting of R^{(y)} with the diagonal terms removed; (2) the identity
#   R^{(y')} - R^{(y)} = (T-1) sum_{h notin Delta} w s_y  -  sum_x (T_x-1) sum_{h != x} w M_{x,y};
# (3) size of |R^{(y')}-R^{(y)}| * y / H   (claimed <= c_delta L0^12; actual size is O(1));
# (4) non-negativity of s, M_x (used in the proof), including p=3.
from common import *

YP = 400000
PR = [p for p in primes_upto(YP) if p % 2]


def local_tables(delta, ps):
    return [(p, float(G_p(p, delta)), float(a_p(p, delta)), float(b_p(p, delta))) for p in ps]


def s_and_M(h, delta, tab):
    s = 1.0
    M = {0: 1.0, delta: 1.0, -delta: 1.0}
    for p, G, a, b in tab:
        def g(z):
            return G * (1 + a * (z % p == 0) + b * (((z - delta) % p == 0) + ((z + delta) % p == 0)))
        s *= g(h)
        for x in M:
            gx = g(x)
            M[x] *= gx if (h - x) % p == 0 else (p - gx) / (p - 1)
    return s, M


def R_y(H, delta, y):
    tab = local_tables(delta, [p for p in PR if p <= y])
    Delta = (0, delta, -delta)
    Rdef = 0.0   # definition: sum_h w(h) rho(h)
    Ralt = 0.0   # diagonal removed
    Ss = 0.0
    SM = {x: 0.0 for x in Delta}
    minval = 1e9
    for h in range(-int(H) - 1, int(H) + 2):
        wh = w(h, H)
        if wh == 0:
            continue
        s, M = s_and_M(h, delta, tab)
        minval = min(minval, s, *M.values())
        Rdef += wh * (s - 1 - sum(M[x] - 1 for x in Delta))
        if h not in Delta:
            Ralt += wh * (s - 1)
            Ss += wh * s
        for x in Delta:
            if h != x:
                Ralt -= wh * (M[x] - 1)
                SM[x] += wh * M[x]
    return Rdef, Ralt, Ss, SM, minval


for delta in (1, 3, 15, 2):
    for H in (20.0, 57.3, 150.0):
        if H < max(3, delta):
            continue
        Rbig, Rbig_alt, _, _, _ = R_y(H, delta, YP)
        assert abs(Rbig - Rbig_alt) < 1e-7
        for y in (H + delta, 2 * H, H * H):
            Rdef, Ralt, Ss, SM, mn = R_y(H, delta, y)
            assert abs(Rdef - Ralt) < 1e-7, (Rdef, Ralt)
            assert mn >= -1e-12
            # T, T_x over y < p <= YP
            T = 1.0
            Tx = {0: 1.0, delta: 1.0, -delta: 1.0}
            for p in PR:
                if p <= y:
                    continue
                G = float(G_p(p, delta))
                T *= G
                for x in Tx:
                    Tx[x] *= float(gbar_p(p, x, delta))
            pred = (T - 1) * Ss - sum((Tx[x] - 1) * SM[x] for x in Tx)
            diff = Rbig - Rdef
            assert abs(diff - pred) < 1e-7, (diff, pred)
            print(f"delta={delta:2d} H={H:6.1f} y={y:9.1f}: R^(y)={Rdef:+.6f}  R^(y')-R^(y)={diff:+.3e}  "
                  f"(pred {pred:+.3e});  |diff|*y/H = {abs(diff)*y/H:.4f};  (T-1)y={((T-1)*y):+.3f}")
print("truncation checks OK")
