"""Origin: moved from exp207_parallelogram_count/common207.py (exp 208), with `regions` and `jk` from its
grade207.py; logic unchanged. Only the paths changed: the C source is primelab/paracount.c (para207.c) and builds to
primelab/libparacount.so; HERE is this package directory.
Exp 207: shared setup for the parallelogram counts (tables, generic Euler products, ctypes wrapper of para207.c)."""
import ctypes, math, os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
from .sieve import primes_upto, mangoldt_upto

NSTAT = 13
NAMES = ['Q', 'M173', 'M4N', 'RAW', 'S4N', 'NEAR', 'S2N', 'CNT', 'S2CNT', 'S4R', 'S2SQ', 'M4R', 'M173R']
I = {n: i for i, n in enumerate(NAMES)}
# exp 201's d bins and lower-slot bands (in 1/1000 of N); exp 203 used bands of 0.1
DEDGES = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 4, 3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5, 10 ** 6], np.int64)
BANDS = np.array([0, 50, 100, 150, 200, 250, 300, 350, 400, 450, 500], np.int64)

_lib = None
def lib():
    global _lib
    if _lib is None:
        so = os.path.join(HERE, 'libparacount.so')
        src = os.path.join(HERE, 'paracount.c')
        if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src):
            subprocess.check_call(['gcc', '-O2', '-shared', '-fPIC', '-o', so, src])
        L = ctypes.CDLL(so)
        P = ctypes.POINTER
        L.run_gap.argtypes = [ctypes.c_int64, ctypes.c_int, ctypes.c_int64, ctypes.c_int64,
                              P(ctypes.c_double), P(ctypes.c_double), ctypes.c_int64,
                              P(ctypes.c_int64), ctypes.c_int64, P(ctypes.c_int64), ctypes.c_int64, ctypes.c_int,
                              ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double,
                              P(ctypes.c_int64), ctypes.c_int, P(ctypes.c_int64), ctypes.c_int,
                              ctypes.c_int, ctypes.c_int, P(ctypes.c_double), P(ctypes.c_double), ctypes.c_int64]
        L.run_gap.restype = ctypes.c_int
        L.run_gap_ref.argtypes = list(L.run_gap.argtypes)
        L.run_gap_ref.restype = ctypes.c_int
        L.run_gap.argtypes = L.run_gap.argtypes + [P(ctypes.c_double)] * 5 + [ctypes.c_int64]
        _lib = L
    return _lib

def muz_table(M, z):
    """z-rough local mean of Lambda on odd v: 2 prod_{3<=l<=z} (l/(l-1)) 1[l does not divide v]; 0 on even v."""
    mu = np.zeros(M + 1); mu[1::2] = 2.0
    for l in primes_upto(z)[1:]:
        l = int(l); mu[1::2] *= l / (l - 1.0)
        mu[l::2 * l] = 0.0                      # odd multiples of l
    return mu

def generic_logs(z, L=10 ** 8, tail=True):
    """log prod over primes l > z of s_l(n, n) for n = 4, 3, 2 (to infinity: exact to L, tail -c/(L ln L), c = 6, 3, 1),
    and log prod_{5<=l<=z} s_l(4, 4)."""
    ps = primes_upto(L).astype(float)
    big = ps[ps > z]; sm = ps[(ps >= 5) & (ps <= z)]
    def lg(l, n): return np.log1p(-n / l) - n * np.log1p(-1.0 / l)
    tail = 1.0 / (L * math.log(L)) if tail else 0.0
    out = dict(G4L=float(lg(big, 4).sum()) - 6 * tail, G3L=float(lg(big, 3).sum()) - 3 * tail,
               G2L=float(lg(big, 2).sum()) - tail, G4S=float(lg(sm, 4).sum()) if len(sm) else 0.0)
    return out

class Tables:
    def __init__(self, N2, z, Lgen=10 ** 8, tail=True):
        self.N2 = N2; self.z = z; self.M = N2 + 10
        self.lam = mangoldt_upto(self.M)
        self.muz = muz_table(self.M, z)
        allp = primes_upto(self.M)
        self.lp = np.ascontiguousarray(allp[allp >= 5].astype(np.int64))
        pv = np.nonzero(self.lam > 0)[0]
        self.pp = np.ascontiguousarray(pv[pv % 2 == 1].astype(np.int64))
        g = generic_logs(z, Lgen, tail)
        self.G = {k: math.exp(v) for k, v in g.items()}
        # tables over even m = 2i <= 2 N2 + 4 for the fast path (para207.c run_gap): l | 2i <=> l | i (l odd)
        nt = N2 + 4; self.ntab = nt
        A4 = np.ones(nt); B4 = np.ones(nt); A3 = np.ones(nt); As = np.ones(nt); Bs = np.ones(nt)
        def sf(l, nu, n): return (1 - nu / l) / (1 - 1 / l) ** n
        for l in primes_upto(2 * nt)[2:]:
            l = int(l); fl = float(l); g4 = sf(fl, 4, 4); g3 = sf(fl, 3, 3)
            if l <= z:
                As[::l] *= sf(fl, 2, 4) / g4; Bs[::l] *= sf(fl, 3, 4) / g4
            else:
                A4[::l] *= sf(fl, 2, 4) / g4; B4[::l] *= sf(fl, 3, 4) / g4; A3[::l] *= sf(fl, 2, 3) / g3
        self.tabs = [np.ascontiguousarray(a) for a in (A4, B4, A3, As, Bs)]

    def run(self, g, mode, N1, N2, bands=BANDS, dedges=DEDGES, full=False, m4len=0, nblk=1, ref=False):
        L = lib(); P = ctypes.POINTER
        nb, nd = len(bands) - 1, len(dedges) - 1
        out = np.zeros(nblk * nb * nd * NSTAT)
        m4o = np.zeros(2 * max(m4len, 1))
        bands = np.ascontiguousarray(bands, np.int64); dedges = np.ascontiguousarray(dedges, np.int64)
        dp = lambda a: a.ctypes.data_as(P(ctypes.c_double)); ip = lambda a: a.ctypes.data_as(P(ctypes.c_int64))
        args = [int(g), int(mode), int(N1), int(N2), dp(self.lam), dp(self.muz), self.M, ip(self.pp), len(self.pp),
                ip(self.lp), len(self.lp), int(self.z), self.G['G4L'], self.G['G3L'], self.G['G2L'], self.G['G4S'],
                ip(bands), nb, ip(dedges), nd, int(bool(full)), int(nblk), dp(out), dp(m4o), int(m4len)]
        if ref: rc = L.run_gap_ref(*args)
        else: rc = L.run_gap(*args, *[dp(t) for t in self.tabs], self.ntab)
        if rc < 0: raise ValueError('tables too short')
        res = out.reshape(nblk, nb, nd, NSTAT)
        if nblk == 1: res = res[0]
        if m4len: return res, m4o.reshape(-1, 2)
        return res

def diag(T, N1, N2):
    """sum over even N in [N1, N2) and odd prime powers p < N/2 of Lambda(p)^2 muz(N-p) log(N-p) (the z-centred
    analogue of exp 197's diag_c)."""
    M = T.M; v = np.arange(M + 1, dtype=float)
    f = np.zeros(M + 1); f[1:] = T.muz[1:] * np.log(v[1:])
    cf = np.concatenate([[0.0], np.cumsum(f)])          # cf[m] = sum_{v < m} f(v)
    tot = 0.0
    for p in T.pp:
        p = int(p)
        lo = max(N1 - p, p + 1); hi = N2 - p              # m = N - p in [lo, hi), m > p
        if hi <= lo: continue
        # N even <-> m odd (p odd); f is zero on even m already
        tot += T.lam[p] ** 2 * (cf[hi] - cf[lo])
    return tot

# --- from grade207.py (unchanged) ---
def regions(nb, nd):
    a = np.arange(nb)[:, None] * np.ones(nd)[None, :]; c = np.ones(nb)[:, None] * np.arange(nd)[None, :]
    return {'TOTAL': np.ones((nb, nd), bool), 'UP': a >= 6, 'LOW': a < 6, 'CELL': (a >= 6) & (a < 8) & (c == 10),
            'TOP': a >= 8, 'SHORT': c <= 5, 'UP_d>1e4': (a >= 6) & (c >= 8), 'UP_d<=1e4': (a >= 6) & (c < 8)}

def jk(num, den):
    """ratio sum(num)/sum(den) and its delete-one-group jackknife se (num, den: arrays over groups)."""
    G = len(num); th = num.sum() / den.sum()
    t = np.array([(num.sum() - num[j]) / (den.sum() - den[j]) for j in range(G)])
    return th, float(np.sqrt((G - 1) / G * ((t - t.mean()) ** 2).sum()))
