"""Exp 192: fake primes with the primes' local structure up to z (Cramer-Granville), and exp 173's formula truncated to l <= z.
(primelab.fakeprimes: moved unchanged from exp 192 fake192.py for exp 193; only this line is new.)

Fakes: z-rough integers m >= 2 (no prime factor <= z; with z >= 2 they are odd), each kept independently with probability
q(m) = min(1, c_z / log m), c_z = prod_{l <= z} (1 - 1/l)^-1, and given weight c_z / q(m):
  Lambda~(m) = xi_m c_z / q(m),  E Lambda~(m) = mu(m) = c_z 1{rough},  E Lambda~(m)^2 = s(m) = c_z max(log m, c_z) 1{rough}.
Averaged over m, mu = 1 and s = log m (where q < 1, i.e. every varying slot here), as for Lambda over odd prime powers.
For the fakes every ingredient of exp 173's formula is an Euler product truncated to l <= z (each checked in check192.py):
  S_z(g) = <mu(m) mu(m+g)> = 2 [g even] prod_{3<=l<=z} (1 - 1/(l-1)^2) * ((l-1)/(l-2) if l | g)       (pair factor and main term)
  X_z(o) = <S_z(n+o) mu(n)> = 2 [o odd] prod_{3<=l<=z} (l(l-2)/(l-1)^2 if l | o else 1 + 1/(l-1)^3)
  Gamma_z(k) = <S_z(n) S_z(n+k)> = 2 [k even] prod_{3<=l<=z} (1 + 1/(l-1)^3 if l | k else B_l)
FakeSetup has the attributes primelab.offsets.one and primelab.labelsplit.split read (lam, PV, PW, Sg, X, G), so the same code
evaluates the model and the measured E^2 for fakes. cond() gives E[E_a E_b | fixed slots] exactly at one n: the varying slots
(m >= n/2 > every fixed slot) are independent of the fixed ones, with mean mu and variance v = s - mu^2."""
import math
import numpy as np
from primelab.sieve import primes_upto
from primelab.shifted import Lmax, Bl

class GammaZ:
    def __init__(self, oz):
        self.oz = [int(l) for l in oz]
        self.c = {l: (1 + 1 / (l - 1.0)**3, Bl(l)) for l in self.oz}
    def __call__(self, k):
        if k % 2: return 0.0
        g = 2.0
        for l in self.oz: g *= self.c[l][0] if k % l == 0 else self.c[l][1]
        return g

class FakeSetup:
    def __init__(self, Ntop, z, seed):
        M = int(1.6 * Ntop) + 10
        self.z, self.seed = z, seed
        pz = [int(l) for l in primes_upto(z)]; oz = [l for l in pz if l > 2]
        self.cz = math.prod(1 / (1 - 1 / l) for l in pz)
        rough = np.ones(M + 1, bool); rough[:2] = False
        for l in pz: rough[::l] = False
        logm = np.log(np.maximum(np.arange(M + 1), 2))
        q = np.minimum(1.0, self.cz / logm)
        xi = np.random.default_rng([192, z, seed]).random(M + 1) < q
        self.lam = np.where(rough & xi, self.cz / q, 0.0)
        self.PV = np.nonzero(self.lam)[0].astype(np.int64); self.PW = self.lam[self.PV]
        self.mu = self.cz * rough
        self.v = np.where(rough, self.cz * (np.maximum(logm, self.cz) - self.cz), 0.0)
        F = np.ones(M + 1); r = np.ones(M + 1)
        for l in oz:
            F[l::l] *= (l - 1) / (l - 2); r[l::l] *= (l * (l - 2) / (l - 1)**2) / (1 + 1 / (l - 1.0)**3)
        C2 = math.prod(1 - 1 / (l - 1.0)**2 for l in oz); S2 = math.prod(1 + 1 / (l - 1.0)**3 for l in oz)
        self.Sg = 2 * C2 * F; self.Sg[1::2] = 0.0; self.Sg[0] = 0.0
        self.X = 2 * S2 * r; self.X[0::2] = 0.0
        self.G = GammaZ(oz)

def cond(st, lab, step, nl, kind, n0):
    """(W_cond, Bt_cond): E[sum_a E_a^2] and E[sum_{a != b} E_a E_b] over the varying slots, fixed slots as realized."""
    L = Lmax(n0, 1.0, kind)
    li = lab[1:L + 1]; na = np.bincount(li, minlength=nl).astype(float)
    k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]
    lp = lab[P]; cp = step * lp
    mp = (n0 + cp - P) if kind == 'sum' else (n0 + cp + P)
    Ec = np.array([float((w[lp == a] * st.mu[mp[lp == a]]).sum()) - na[a] * st.Sg[n0 + step * a] for a in range(nl)])
    y0 = int(mp.min()); N = int(mp.max()) - y0 + 1; vv = st.v[y0:y0 + N]
    Bs = []
    for a in range(nl):
        B = np.zeros(N); s = lp == a; np.add.at(B, mp[s] - y0, w[s]); Bs.append(B)
    V = np.array([[float((Bs[a] * Bs[b] * vv).sum()) for b in range(nl)] for a in range(nl)])
    Wc = float((Ec**2).sum() + np.trace(V)); Btc = float(Ec.sum()**2 - (Ec**2).sum() + V.sum() - np.trace(V))
    return Wc, Btc
