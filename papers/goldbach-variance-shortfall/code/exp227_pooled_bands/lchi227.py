"""Exp 227: zeros of L(s, chi_{-3}) on the critical line to height T (sign changes of the real function
Z(t) = exp(i theta(t)) L(1/2 + i t, chi), theta(t) = (t/2) log(3/pi) + Im log Gamma(3/4 + i t/2); chi_{-3} is odd and real,
root number 1), checked against N(T) ~ (T/2pi) log(3T/(2 pi e)); then the long-run mean
e_chi = 4 sum_{gamma > 0} |1 - 2^{-rho}|^2 / |rho|^2 of (E_1 - E_2)^2/(N/2), E_r the far window's centred count in the class
r mod 3 (explicit formula for psi(x, chi), independent ordinates assumed), with its tail estimate.
Usage: python3 lchi227.py T -> lchi227_zeros.npy, lchi227_out.txt"""
import os, sys, math, time
import numpy as np
import mpmath as mp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
mp.mp.dps = 20
T = float(sys.argv[1]) if len(sys.argv) > 1 else 400.0
chi = [0, 1, -1]
def Z(t):
    s = mp.mpc(0.5, t); th = (t / 2) * mp.log(3 / mp.pi) + mp.im(mp.loggamma(mp.mpc(0.75, t / 2)))
    return mp.re(mp.exp(1j * th) * mp.dirichlet(s, chi))
t0 = time.time(); h = 0.05; ts = np.arange(0.5, T, h); zs = []
prev = Z(ts[0])
for i in range(1, len(ts)):
    cur = Z(ts[i])
    if prev * cur < 0:
        zs.append(float(mp.findroot(Z, (ts[i - 1], ts[i]), solver='bisect', tol=1e-12)))
    prev = cur
zs = np.array(zs); np.save(os.path.join(HERE, 'lchi227_zeros.npy'), zs)
NT = T / (2 * math.pi) * math.log(3 * T / (2 * math.pi * math.e))
rho = 0.5 + 1j * zs; e_chi = float((4 * np.abs(1 - 2.0 ** (-rho)) ** 2 / np.abs(rho) ** 2).sum())
# tail: zeros above T, density (1/2pi) log(3t/2pi), |1-2^{-rho}|^2 ~ 1 + 1/2 on average (|2^{-rho}|^2 = 1/2), so 4 * 1.5 * int dt log(3t/2pi)/(2 pi t^2)
tail = float(mp.quad(lambda t: 4 * 1.5 * mp.log(3 * t / (2 * mp.pi)) / (2 * mp.pi * t ** 2), [T, mp.inf]))
out = [provenance_line(), f'L(s, chi_-3): {len(zs)} zeros to T = {T} ({time.time() - t0:.0f} s); N(T) ~ {NT:.1f}; first zeros {zs[:5].round(4).tolist()}',
       f'e_chi long-run mean: {e_chi:.4f} from the zeros + tail {tail:.4f} = {e_chi + tail:.4f}   (zeta: 0.1875)']
txt = '\n'.join(out); print(txt); open(os.path.join(HERE, 'lchi227_out.txt'), 'w').write(txt + '\n')
