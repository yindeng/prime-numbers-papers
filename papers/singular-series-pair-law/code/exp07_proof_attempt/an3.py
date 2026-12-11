"""Cesaro weights (1-|h|/H)^r, r = 1,2,3: exact sums, cusp-model sums and the remainder R^{(r)}(H).

Uses ssum3 outputs (prefix moments S_j(x) = sum_{h<=x} h^j (v-1), j = 0..3)."""
import os, subprocess, math
from mpmath import mp, mpf, e1, log, binomial

mp.dps = 34
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "out3")
os.makedirs(OUT, exist_ok=True)


def fname(mode, N, D, h0=0):
    tag = "_".join(str(d) for d in D)
    return os.path.join(OUT, f"{mode}_{N}_{tag}" + (f"_h{h0}" if mode == "f" else "") + ".txt")


def cmd(mode, N, D, h0=0):
    args = [os.path.join(HERE, "ssum3"), mode, str(N)]
    if mode == "f":
        args.append(str(h0))
    return args + [str(d) for d in D]


def run(mode, N, D, h0=0, allow=1 << 27):
    fn = fname(mode, N, D, h0)
    if not os.path.exists(fn):
        if N > allow:
            raise FileNotFoundError(fn)
        with open(fn + ".tmp%d" % os.getpid(), "w") as f:
            subprocess.check_call(cmd(mode, N, D, h0), stdout=f)
        os.rename(fn + ".tmp%d" % os.getpid(), fn)
    return fn


def diffs(D):
    m = {}
    for a in D:
        for b in D:
            m[a - b] = m.get(a - b, 0) + 1
    return m


def powsum(x, j):
    x = mpf(x)
    return [x, x * (x + 1) / 2, x * (x + 1) * (2 * x + 1) / 6, (x * (x + 1) / 2) ** 2][j]


class Series:
    def __init__(self, mode, N, D, h0=0):
        self.mode, self.N, self.D, self.h0 = mode, N, D, h0
        k = len(D)
        dd = diffs(D)
        self.skip = sorted(h for h in dd if h > 0) if mode == "s" else []
        self.raw, self.V = {}, {}
        with open(run(mode, N, D, h0)) as f:
            for line in f:
                t = line.split()
                if t[0] == "#" and t[1] == "mode":
                    self.Y = int(t[6])
                elif t[0] == "V":
                    self.V[int(t[1])] = mpf(t[2])
                elif t[0] == "P":
                    self.raw[int(t[1])] = [mpf(z) for z in t[2:6]]
        LY = log(self.Y)
        s2, s3 = e1(LY), e1(2 * LY)
        logT = (-k * k * s2 - 2 * k**3 * s3) if mode == "s" else -dd.get(h0, 0) * s2
        self.T = mp.e ** logT
        for h in self.V:
            self.V[h] *= self.T

    def pref(self, x):
        if x <= 0:
            return [mpf(0)] * 4
        T = self.T
        sk = [h for h in self.skip if h <= x]
        return [T * self.raw[x][j] + (T - 1) * (powsum(x, j) - sum(mpf(h) ** j for h in sk)) for j in range(4)]


def Hgrid(N, jmin=80):
    out, j = [], jmin
    while True:
        H = int(math.floor(2 ** (j / 8.0) + 0.5))
        if H > N:
            return out
        out.append(H)
        j += 1


def wsum(S, x, H, shift, r, x0=0):
    """sum_{x0 < n <= x} (1 - (n+shift)/H)^r (v(n)-1)."""
    p, q = S.pref(x), S.pref(x0)
    c = 1 - mpf(shift) / H
    return sum(binomial(r, j) * c ** (r - j) * (mpf(-1) / H) ** j * (p[j] - q[j]) for j in range(r + 1))


def F_excl(S, H, r=1):
    return 2 * wsum(S, H - 1, H, 0, r)


def principal(N, D, H, r=1, parts=False):
    dd = diffs(D)
    tot, det = mpf(0), {}
    for h0 in sorted(dd):
        a = abs(h0)
        Sf = Series("f", N, D, a)
        # h > 0 side of cusp +a  (h = a+n, n>=1; and h = a-n, 1<=n<a)
        up = wsum(Sf, H - 1 - a, H, a, r) + sum((1 - mpf(a - n) / H) ** r * (Sf.V[n] - 1) for n in range(1, a))
        # h > 0 side of cusp -a  (h = n-a, n > a)
        dn = wsum(Sf, H - 1 + a, H, -a, r, x0=a)
        v = up + dn + ((Sf.V[a] - 1) if h0 != 0 else 0)     # two sides + the h = 0 term
        det[h0] = v
        tot += v
    return (tot, det) if parts else tot
