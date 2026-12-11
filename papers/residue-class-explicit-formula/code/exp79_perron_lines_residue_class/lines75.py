#!/usr/bin/env python3
"""Experiment 75: Perron-line decomposition of the window count of S-integers, S = {p = 1 mod 5}.
sum_{n in N_S} w(log n/x) = (1/2 pi i) int_{(c)} zeta_S(s) x^s what(s) ds + H_c + Z_c,
   w(u)=exp(-u^2/2 d^2), what(s)=sqrt(2 pi) d exp(d^2 s^2/2);
   H_c = Hankel integral around the real slit [c,1] (the main term, Selberg-Delange to all orders);
   Z_c = the cuts of all zeros of zeta and L(.,chi) mod 5 (and A's quarter-poles) between Re s = c and 1.
zeta_S on the slit plane: log zeta_S(s) = (1/4) sum_m (1/m) sum_{j|m} mu(j) sum_chi log L(m s, chi^j),
   each log L continued horizontally from Re z = 1.2 (slits leftward from every zero; the pole of zeta handled as U - Log(z-1)).
"""
import sys, numpy as np
from math import factorial
B2 = [1/6, -1/30, 1/42, -1/30, 5/66, -691/2730, 7/6, -3617/510]
CHI = {}  # chi_j(a): a in 1..4, generator 2: 2^1=2,2^2=4,2^3=3,2^4=1 ; chi_j(2^k)=i^{jk}
for j in range(4):
    v = {}
    for k in range(1, 5): v[pow(2, k, 5)] = 1j**(j*k)
    CHI[j] = v
def chi_of_p(j, p):
    return 0 if p % 5 == 0 else CHI[j][p % 5]

def hurwitz_vec(s, a, N=None):
    """zeta(s,a) for an array of complex s (Re s > 0.1), Euler-Maclaurin, vectorised; accuracy ~1e-12 for |t|<6000."""
    s = np.asarray(s, dtype=complex).ravel()
    if N is None: N = int(np.max(np.abs(s.imag))) + 60
    n = np.arange(0, N, dtype=float) + a
    ln = np.log(n)
    out = np.zeros(s.shape, dtype=complex)
    CH = max(1, int(3e6 // N))
    for i in range(0, s.size, CH):
        ss = s[i:i+CH][:, None]
        out[i:i+CH] = np.exp(-ss*ln[None, :]).sum(axis=1)
    Na = float(N) + a
    out += Na**(1-s)/(s-1) + 0.5*Na**(-s)
    for j, b in enumerate(B2, start=1):
        if j == 1: poch = s.copy()
        else: poch = poch*(s+2*j-3)*(s+2*j-2)
        out += b/factorial(2*j)*poch*Na**(-s-2*j+1)
    return out

def Lfun(z, j):
    """L(z, chi_j) mod 5; for j=0 the principal character (Euler factor at 5 removed)."""
    z = np.asarray(z, dtype=complex).ravel()
    N = int(np.max(np.abs(z.imag))) + 60
    tot = np.zeros(z.shape, dtype=complex)
    for a in range(1, 5):
        tot += CHI[j][a]*hurwitz_vec(z, a/5, N)
    return 5.0**(-z)*tot

def hfun(z, j):
    """h = (z-1) L for the principal character, else L."""
    v = Lfun(z, j)
    if j == 0: v = v*(np.asarray(z, dtype=complex).ravel()-1)
    return v

PR = [p for p in range(2, 20000) if all(p % q for q in range(2, int(p**0.5)+1))]
def logL_series(z, j, kmax=8):
    """log L(z,chi_j) by the prime-power series, Re z >= 2.5."""
    z = np.asarray(z, dtype=complex).ravel()
    out = np.zeros(z.shape, dtype=complex)
    for p in PR:
        c = chi_of_p(j, p)
        if c == 0: continue
        lp = np.log(p)
        for k in range(1, kmax+1):
            out += (c**k)/k*np.exp(-k*z*lp)
    return out

class SlitLogL:
    """log L(z,chi_j) on the slit plane, Re z in [0.1, 3]: U = continuous log of h, U fixed on the real axis from the series at z=3,
    carried vertically along Re z = 1.2, then horizontally to Re z = r. For j=0 returns U - Log(z-1)."""
    def __init__(self, j, Tmax, dt=0.02):
        self.j = j
        # real-axis base: 3 -> 1.2
        r = np.linspace(3.0, 1.2, 400)
        h = hfun(r, j)
        ph = np.unwrap(np.angle(h))
        base = logL_series(np.array([3.0]), j)[0]
        if j == 0: base = base + np.log(2.0)  # (3-1) factor
        ph = ph - ph[0] + base.imag
        self.U12 = np.log(abs(h[-1])) + 1j*ph[-1]
        t = np.arange(0, Tmax+dt, dt)
        hv = hfun(1.2 + 1j*t, j)
        phv = np.unwrap(np.angle(hv)); phv = phv - phv[0] + self.U12.imag
        self.t = t; self.Uim = phv; self.Ure = np.log(np.abs(hv))
    def __call__(self, z, nseg=16):
        """z: array with Im z >= 0 (caller uses conjugate symmetry of zeta_S, not of L)."""
        z = np.asarray(z, dtype=complex).ravel()
        T = z.imag; r = z.real
        lam = np.linspace(0, 1, nseg)[None, :]
        path = (1.2 + (r[:, None]-1.2)*lam) + 1j*T[:, None]
        h = hfun(path.ravel(), self.j).reshape(path.shape)
        ph = np.unwrap(np.angle(h), axis=1)
        U0im = np.interp(T, self.t, self.Uim)
        U = np.log(np.abs(h[:, -1])) + 1j*(ph[:, -1] - ph[:, 0] + U0im)
        if self.j == 0: U = U - np.log(z - 1)
        return U

MU = {1: 1, 2: -1, 3: -1, 4: 0, 5: -1, 6: 1, 7: -1, 8: 0, 9: 0, 10: 1, 11: -1, 12: 0, 13: -1, 14: 1, 15: 1, 16: 0}
def coefs(mmax):
    """coef[m][psi] with log zeta_S(s) = sum_m sum_psi coef[m][psi] log L(m s, psi)."""
    out = {}
    for m in range(1, mmax+1):
        c = np.zeros(4)
        for jj in range(1, m+1):
            if m % jj: continue
            mu = MU.get(jj, None)
            if mu is None:
                # mobius for larger jj
                n = jj; mu = 1; q = 2
                while q*q <= n:
                    if n % q == 0:
                        n //= q; mu = -mu
                        if n % q == 0: mu = 0; break
                    q += 1
                if n > 1: mu = -mu
            if mu == 0: continue
            for chi in range(4):
                psi = (chi*jj) % 4
                c[psi] += mu
        out[m] = c/(4*m)
    return out

def zetaS_line(c, tgrid, sls, mmax=60):
    """zeta_S(c+it) on the slit plane for t >= 0."""
    s = c + 1j*tgrid
    logz = np.zeros(s.shape, dtype=complex)
    CO = coefs(mmax)
    for m in range(1, mmax+1):
        co = CO[m]
        if not np.any(co): continue
        z = m*s
        for psi in range(4):
            if co[psi] == 0: continue
            if m*c < 2.5:
                nseg = 16 if m*c < 1.2 else 4
                v = np.zeros(z.shape, dtype=complex)
                CH = 3000
                for i in range(0, z.size, CH):
                    v[i:i+CH] = sls[psi](z[i:i+CH], nseg=nseg)
            else:
                v = logL_series(z, psi, kmax=4)
            logz += co[psi]*v
    return np.exp(logz)

def line_integral(zS, c, tgrid, xs, delta):
    """L(c; x) = (1/pi) Re int_0^T zeta_S(c+it) x^{c+it} what(c+it) dt, piecewise-linear Filon; non-finite nodes dropped."""
    ok = np.isfinite(zS)
    tg = tgrid[ok]; F = zS[ok]*np.sqrt(2*np.pi)*delta*np.exp(delta**2*(c+1j*tg)**2/2)
    t0, t1 = tg[:-1], tg[1:]; f0, f1 = F[:-1], F[1:]; h = t1 - t0
    out = []
    for x in xs:
        om = np.log(x)
        e0, e1 = np.exp(1j*om*t0), np.exp(1j*om*t1)
        I0 = (e1 - e0)/(1j*om)
        I1 = (e1*h)/(1j*om) - (e1 - e0)/(1j*om)**2
        val = (f0*I0 + (f1-f0)/h*I1).sum()
        out.append(float((x**c*val/np.pi).real))
    return np.array(out)

def main_term(c, xs, delta, sls, eps=1e-10, K=400, pw=4/3):
    """H_c(x) = (1/2 pi i) int_c^1 [zeta_S(sig - i0) - zeta_S(sig + i0)] x^sig what(sig) dsig (sign fixed empirically).
    Substitution sig = 1 - (1-c) v^{4/3} removes the (1-sig)^{-1/4} endpoint singularity; Gauss-Legendre on v.
    (The first run used v^4 grading with eps=1e-7: nodes closer to 1 than eps gave a 7e-5 relative error, since fixed.)"""
    v, wv = np.polynomial.legendre.leggauss(K)
    v = (v+1)/2; wv = wv/2
    sig = 1 - (1-c)*v**pw; dsig = (1-c)*pw*v**(pw-1)*wv
    zp = sig + 1j*eps
    up = zetaS_line_pts(zp, sls); um = np.conj(up)   # zeta_S has real coefficients: zeta_S(conj z) = conj zeta_S(z)
    jump = um - up
    out = []
    for x in xs:
        wh = np.sqrt(2*np.pi)*delta*np.exp(delta**2*sig**2/2)
        out.append(float(((jump*x**sig*wh*dsig).sum()/(2j*np.pi)).real))
    return np.array(out)

def zetaS_line_pts(z, sls, mmax=60):
    logz = np.zeros(z.shape, dtype=complex)
    CO = coefs(mmax)
    for m in range(1, mmax+1):
        co = CO[m]
        if not np.any(co): continue
        zz = m*z
        for psi in range(4):
            if co[psi] == 0: continue
            if np.min(zz.real) < 2.5:
                v = sls[psi](zz, nseg=16)
            else:
                v = logL_series(zz, psi, kmax=4)
            logz += co[psi]*v
    return np.exp(logz)

def measured(fn, xs, delta):
    a = np.fromfile(fn, dtype=np.uint32).astype(np.float64)
    out = []
    for x in xs:
        lo = np.searchsorted(a, x*np.exp(-7*delta)); hi = np.searchsorted(a, x*np.exp(7*delta))
        u = np.log(a[lo:hi]/x)
        out.append(float(np.exp(-u*u/(2*delta*delta)).sum()))
    return np.array(out)

def find_zeros(sls_unused, Tmax, dt=0.005):
    """zeros of zeta and L(.,chi) mod 5 on the critical line below Tmax (local minima of |L| refined by secant on the phase-rotated function)."""
    t = np.arange(0.5, Tmax, dt)
    zs = {}
    for j in range(4):
        v = Lfun(0.5 + 1j*t, j); av = np.abs(v)
        idx = np.where((av[1:-1] < av[:-2]) & (av[1:-1] < av[2:]) & (av[1:-1] < 0.3))[0] + 1
        out = []
        for i in idx:
            # parabolic refinement of the minimum of |L|^2 then two Newton-like steps on |L|^2 via finite differences
            tt = t[i]; hstep = dt
            for _ in range(4):
                f = lambda u: abs(Lfun(np.array([0.5+1j*u]), j)[0])**2
                f0, fp, fm = f(tt), f(tt+hstep), f(tt-hstep)
                d1 = (fp-fm)/(2*hstep); d2 = (fp-2*f0+fm)/hstep**2
                if d2 <= 0: break
                tt = tt - d1/d2; hstep /= 4
            if abs(Lfun(np.array([0.5+1j*tt]), j)[0]) < 1e-6: out.append(tt)
        zs[j] = np.array(out)
    return zs

if __name__ == '__main__':
    delta = float(sys.argv[1]); Tmax = float(sys.argv[2]); cs = [float(a) for a in sys.argv[3:]]
    xs = np.exp(np.linspace(np.log(2.5e7), np.log(9e8), 48))
    np.save('xs.npy', xs)
    mmax_slit = int(np.ceil(2.5/min(cs)))
    sls = [SlitLogL(j, Tmax*mmax_slit + 5) for j in range(4)]
    print('slit tables built', flush=True)
    try:
        Z = np.load('zeros75.npz'); zeros = {j: Z['z%d' % j] for j in range(4)}
    except Exception:
        zeros = find_zeros(None, Tmax)
        np.savez('zeros75.npz', **{'z%d' % j: zeros[j] for j in range(4)})
    print('zeros:', {j: len(zeros[j]) for j in range(4)}, flush=True)
    allz = np.concatenate([zeros[j] for j in range(4)])
    try: Sw = np.load('Sw.npy')
    except Exception:
        Sw = measured('S1e9.bin', xs, delta); np.save('Sw.npy', Sw)
    for c in cs:
        base = np.arange(0, Tmax, 0.02)
        extra = [np.array([1e-7])]
        if c < 0.5: extra.append(np.concatenate([allz-1e-7, allz+1e-7]))
        if c < 0.25: extra.append(np.concatenate([allz/2-1e-7, allz/2+1e-7]))
        tgrid = np.unique(np.concatenate([base] + extra)); tgrid = tgrid[tgrid > 0]
        zS = zetaS_line(c, tgrid, sls)
        np.save('zS_%g.npy' % c, zS); np.save('tgrid_%g.npy' % c, tgrid)
        L = line_integral(zS, c, tgrid, xs, delta)
        H = main_term(c, xs, delta, sls) if c < 1 else np.zeros_like(xs)
        np.save('L_%g.npy' % c, L); np.save('H_%g.npy' % c, H)
        print('c=%g  max log|zeta_S|=%.2f  rms L=%.1f  rms(Sw-H)=%.1f  rms(Sw-H-L)=%.1f  rms(Sw+H-L)=%.1f' % (
            c, np.log(np.abs(zS[np.isfinite(zS)])).max(), np.sqrt((L**2).mean()), np.sqrt(((Sw-H)**2).mean()),
            np.sqrt(((Sw-H-L)**2).mean()), np.sqrt(((Sw+H-L)**2).mean())), flush=True)
