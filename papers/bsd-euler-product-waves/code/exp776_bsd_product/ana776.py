"""Exp 776 analysis.  For each curve: log P(x) = (C-code sum over good p >= 5) + log of local factors at p = 2, 3 and
bad p <= x;  log C = log(sqrt 2) + r*gamma_E + log r! - log L^(r)(1);  D(t) = t*(log P - r log t - log C), t = log x.
Model F1(t) = 2 sum sin(g t)/g;  F2 = F1 - (2/t) sum cos(g t)/g^2  (zeros 0 < g <= 300).  Smoothed versions:
Gaussian kernel in t of width SIG (data: discrete convolution on the 0.005 grid; model: exact, factor exp(-g^2 SIG^2/2)).
Usage: ana776.py RAW TMIN TMAX [SIG]   (statistics over t in [TMIN, TMAX]; smoothing needs 4 SIG margins inside data)
Prints one line per curve and pooled lines."""
import sys, math, numpy as np
from mpmath import mpf, log as mlog, euler, factorial
raw, TMIN, TMAX = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); SIG = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05
lv, zs = {}, {}
for l in open("lvals776.txt"):
    if l.startswith("#"): continue
    f = l.split(); lv[int(f[0])] = (int(f[1]), mpf(f[2]), [(int(a.split(":")[0]), float(a.split(":")[1])) for a in f[3:]])
for l in open("zeros776.txt"):
    f = l.split(); zs[int(f[0])] = np.array([float(x) for x in f[1:]])
data, cur = {}, None
for l in open(raw):
    if l.startswith("E "): cur = int(l.split()[1]); data[cur] = []
    elif l.startswith("C "): f = l.split(); data[cur].append((float(f[1]), float(f[2])))
def model(g, t, sig=0.0):
    w = np.exp(-0.5 * (g * sig) ** 2)
    s1 = 2 * (np.sin(np.outer(t, g)) * (w / g)).sum(1)
    s2 = 2 * (np.cos(np.outer(t, g)) * (w / g ** 2)).sum(1)
    return s1, s1 - s2 / t
def smooth(y, sig, h=0.005):
    k = int(round(4 * sig / h)); u = np.arange(-k, k + 1) * h; w = np.exp(-0.5 * (u / sig) ** 2); w /= w.sum()
    return np.convolve(y, w, mode="same"), k
print("# N r | lnR(xmax) lnR_noSqrt2 | meanD meanF1 mean(D-F2) | rms D, F1, D-F1, D-F2, trunc | smoothed rms D, D-F1, D-F2, corr(D,F2)")
for N in data:
    r, Lr, loc = lv[N]
    logC = float(mlog(mpf(2)) / 2 + r * euler + mlog(factorial(r)) - mlog(Lr))
    x = np.array([a for a, b in data[N]]); S = np.array([b for a, b in data[N]])
    for p, fac in loc: S = S + np.where(x >= p, math.log(fac), 0.0)
    t = np.log(x); D = t * (S - r * np.log(t) - logC)
    g = zs[N]; F1, F2 = model(g, t)
    # truncation noise from zeros above 300: mean square 2 sum_{g>300} 1/g^2 ~ 2 * dens(300)/300, dens = log(N g^2/(4 pi^2))/(2 pi)
    tr = math.sqrt(2 * (math.log(N * 300 ** 2 / (4 * math.pi ** 2)) / (2 * math.pi)) / 300)
    m = (t >= TMIN) & (t <= TMAX)
    Ds, k = smooth(D, SIG); _, F2s = model(g, t, SIG); F1s, _ = model(g, t, SIG)
    ms = m.copy(); ms[:k] = False; ms[len(ms) - k:] = False
    rms = lambda v, mm: float(np.sqrt(np.mean(v[mm] ** 2)))
    i = np.where(m)[0][-1]
    lnR = D[i] / t[i]
    cr = float(np.corrcoef(Ds[ms], F2s[ms])[0, 1])
    print(f"{N} {r} | {lnR:+.4f} {lnR + math.log(2) / 2:+.4f} | {D[m].mean():+.3f} {F1[m].mean():+.3f} {(D - F2)[m].mean():+.3f} | "
          f"{rms(D, m):.3f} {rms(F1, m):.3f} {rms(D - F1, m):.3f} {rms(D - F2, m):.3f} {tr:.3f} | "
          f"{rms(Ds, ms):.3f} {rms(Ds - F1s, ms):.4f} {rms(Ds - F2s, ms):.4f} {cr:.4f}")
