"""Load ssum outputs; build F_excl(H), the cusp-model sums, and the remainder R(H)."""
import os, subprocess, math
from mpmath import mp, mpf, e1, log

mp.dps = 30
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out")
os.makedirs(OUT, exist_ok=True)


def fname(mode, N, D, h0=0):
    tag = "_".join(str(d) for d in D)
    return os.path.join(OUT, f"{mode}_{N}_{tag}" + (f"_h{h0}" if mode == "f" else "") + ".txt")


def cmd(mode, N, D, h0=0):
    args = [os.path.join(HERE, "ssumf"), mode, str(N)]
    if mode == "f":
        args.append(str(h0))
    return args + [str(d) for d in D]


def run(mode, N, D, h0=0):
    fn = fname(mode, N, D, h0)
    if not os.path.exists(fn):
        if N > (1 << 27):
            raise FileNotFoundError(fn + " (large runs are queued separately)")
        with open(fn + ".tmp", "w") as f:
            subprocess.check_call(cmd(mode, N, D, h0), stdout=f)
        os.rename(fn + ".tmp", fn)
    return fn


def diffs(D):
    m = {}
    for a in D:
        for b in D:
            m[a - b] = m.get(a - b, 0) + 1
    return m  # h0 -> m(h0)


class Series:
    """Prefix sums of (v-1) and h(v-1), with the factor from primes > Y applied."""

    def __init__(self, mode, N, D, h0=0):
        self.mode, self.N, self.D, self.h0 = mode, N, D, h0
        k = len(D)
        dd = diffs(D)
        self.skip = sorted(h for h in dd if h > 0) if mode == "s" else []
        raw, self.V = {}, {}
        with open(run(mode, N, D, h0)) as f:
            for line in f:
                t = line.split()
                if t[0] == "#" and t[1] == "mode":
                    self.Y = int(t[6])
                elif t[0] == "V":
                    self.V[int(t[1])] = mpf(t[2])
                elif t[0] == "P":
                    raw[int(t[1])] = (mpf(t[2]), mpf(t[3]))
        LY = log(self.Y)
        s2, s3 = e1(LY), e1(2 * LY)          # sum_{p>Y} p^-2, p^-3
        if mode == "s":
            logT = -k * k * s2 - 2 * k**3 * s3
        else:
            m = dd.get(h0, 0)
            logT = -m * s2
        self.T = mp.e ** logT
        for h in self.V:
            self.V[h] *= self.T
        self.raw = raw
        self.S = {0: (mpf(0), mpf(0))}

    def pref(self, x):
        """(S0, S1) at x with tail factor applied."""
        if x <= 0:
            return mpf(0), mpf(0)
        r0, r1 = self.raw[x]
        sk = [h for h in self.skip if h <= x]
        cnt = x - len(sk)
        sm = mpf(x) * (x + 1) / 2 - sum(sk)
        T = self.T
        return T * r0 + (T - 1) * cnt, T * r1 + (T - 1) * sm


def Hgrid(N, jmin=80):
    out = []
    j = jmin
    while True:
        H = int(math.floor(2 ** (j / 8.0) + 0.5))
        if H > N:
            break
        out.append(H)
        j += 1
    return out


def F_excl(S, H):
    """sum over 0<|h|<H, h not in D-D, of (1-|h|/H)(s_D(h)-1)."""
    s0, s1 = S.pref(H - 1)
    return 2 * (s0 - s1 / H)


def cusp_sum(Sf, a, H, sign):
    """sum over 1<=h<H, h != h0, of (1-h/H)(f(|h-h0|)-1) for h0 = sign*a, a>=0, f = f_a."""
    if sign >= 0:
        s0, s1 = Sf.pref(H - 1 - a)
        tot = (1 - mpf(a) / H) * s0 - s1 / H
        for n in range(1, a):                      # h = a-n, 1 <= h < a
            tot += (1 - mpf(a - n) / H) * (Sf.V[n] - 1)
        return tot
    s0, s1 = Sf.pref(H - 1 + a)
    b0, b1 = Sf.pref(a)
    return (1 + mpf(a) / H) * (s0 - b0) - (s1 - b1) / H


def principal(N, D, H, parts=False):
    """P(H) = sum_{h0 in D-D} sum_{|h|<H, h != h0} (1-|h|/H)(M_{h0}(h)-1), from direct sums."""
    dd = diffs(D)
    tot, det = mpf(0), {}
    for h0 in sorted(dd):
        a = abs(h0)
        Sf = Series("f", N, D, a)
        v = 2 * cusp_sum(Sf, a, H, 1 if h0 >= 0 else -1)
        if h0 != 0:
            v += Sf.V[a] - 1                       # the h = 0 term of cusp h0 (and of -h0, by symmetry)
        det[h0] = v
        tot += v
    return (tot, det) if parts else tot
