"""Exp 30: r(h) = sum_{n<=X-h} Λ(n)Λ(n+h) for ALL 0<h<X via FFT autocorrelation (prime powers included).
E(X,h) = r(h) - S(h)(X-h).  Saves r for even h and S(h). usage: python3 fullrange.py LOG2X"""
import sys, numpy as np, time
from numpy import log
k = int(sys.argv[1]); X = 1 << k
t0 = time.time()
# Λ(n) for n <= X
s = np.ones(X+1, bool); s[:2] = False
for i in range(2, int(X**.5)+1):
    if s[i]: s[i*i::i] = False
p = np.nonzero(s)[0]
lam = np.zeros(X+1); lam[p] = log(p)
for q in p[p <= int(X**.5)]:
    qq = q*q
    while qq <= X: lam[qq] = log(q); qq *= q
print(f"X=2^{k}={X}, pi={len(p)}, sum Λ={lam.sum():.6g}, sum Λ^2={np.dot(lam,lam):.6g}  ({time.time()-t0:.0f}s)", flush=True)
f = np.zeros(2*X); f[:X+1] = lam
F = np.fft.rfft(f); del f
r = np.fft.irfft(F*np.conj(F), 2*X)[:X]; del F     # r[h] = sum_n lam[n] lam[n+h]
print(f"fft done ({time.time()-t0:.0f}s); r[0]={r[0]:.6g} r[2]={r[2]:.6g}", flush=True)
# exact check of a few values
for h in (2, 6, 1000, X//2):
    direct = np.dot(lam[:X+1-h], lam[h:X+1]); print(f"  check h={h}: fft {r[h]:.6g} direct {direct:.6g} diff {r[h]-direct:+.3g}")
# singular series for even h, via sieve on odd prime factors
hs = np.arange(2, X, 2)
C2 = np.prod(1 - 1/(p[1:p.searchsorted(10**6)].astype(float)-1)**2)
S = np.full(len(hs), 2*C2)
for q in p[1:]:                       # odd primes q <= X/2
    if q > X//2: break
    S[q-1::q] *= (q-1)/(q-2)          # h=2j with q|j -> index j-1
E = r[hs] - S*(X - hs)
np.savez_compressed(f"full_{k}.npz", hs=hs, r=r[hs], S=S, E=E, X=X, r0=r[0])
print(f"saved ({time.time()-t0:.0f}s). mean E/sqrtX={E.mean()/X**.5:+.3f}; E(N)=sum_h E^2 (even h) = {np.dot(E,E):.6g}; /(X^2 ln^2 X) = {np.dot(E,E)/(X**2*log(X)**2):.4f}")
