"""Moments of S(alpha)=sum_{n<=X} Λ(n)e(n alpha) on Farey arcs. usage: python3 smoments.py k"""
import sys, numpy as np, subprocess
from numpy import log
k = int(sys.argv[1]); X = 1 << k; N = 2*X; L = log(X)
s = np.ones(X+1, bool); s[:2] = False
for i in range(2, int(X**.5)+1):
    if s[i]: s[i*i::i] = False
p = np.nonzero(s)[0]; lam = np.zeros(N); lam[p] = log(p)
for q in p[p <= int(X**.5)]:
    qq = q*q
    while qq <= X: lam[qq] = log(q); qq *= q
S2 = np.abs(np.fft.fft(lam))**2 / N      # |S(j/N)|^2 / N  so that sum_j = sum Λ^2 = ∫|S|^2
sumL2 = np.dot(lam, lam)
print(f"X=2^{k}  ∫|S|^2 = ΣΛ^2 = {sumL2:.6e} = X(lnX - {L - sumL2/X:.3f});  ∫|S|^4 = {np.sum(S2**2)*N:.6e} = X^3 * {np.sum(S2**2)*N/X**3:.4f}")
S2.tofile(f'S2_{k}.bin'); (S2**2 * N).tofile(f'S4_{k}.bin')
Q = int(N**0.5)
subprocess.run(['./farey', str(N), str(Q), f'S2_{k}.bin', f'fS2_{k}.txt'], check=True)
subprocess.run(['./farey', str(N), str(Q), f'S4_{k}.bin', f'fS4_{k}.txt'], check=True)
q, m2, c = np.loadtxt(f'fS2_{k}.txt', unpack=True); _, m4, _ = np.loadtxt(f'fS4_{k}.txt', unpack=True)
# bump mass model: X * mu^2(q)/phi(q) per q (all a), i.e. sum over q<=Q0 of X mu^2/phi
def mu_phi(n):
    mu = np.ones(n+1, int); phi = np.arange(n+1)
    for pr in p[p <= n]:
        mu[pr::pr] *= -1; mu[pr*pr::pr*pr] = 0; phi[pr::pr] = phi[pr::pr]//pr*(pr-1)
    return mu, phi
mu, phi = mu_phi(Q)
print(f"Farey order Q={Q}=X^{log(Q)/L:.3f}.  Σ_{{q<=√X}} μ²/φ = {np.sum(mu[1:int(X**.5)+1]**2/phi[1:int(X**.5)+1]):.4f} vs ½lnX+1.33 = {0.5*L+1.33:.3f}")
print(" q-range        ∫|S|^2/X   bump model Σμ²X/φ /X   ∫|S|^4 /(X^2 ln^2X)   measure   κ_eff=(∫|S|^4)(measure)/(∫|S|^2)^2")
tot2 = tot4 = 0
for e in range(0, int(log(Q)/log(2))+2):
    lo, hi = 2**e, 2**(e+1); sel = (q >= lo) & (q < hi)
    if not sel.sum(): continue
    I2 = m2[sel].sum(); I4 = m4[sel].sum(); meas = c[sel].sum()/N
    bump = X*np.sum(mu[lo:min(hi,Q+1)]**2/phi[lo:min(hi,Q+1)])
    tot2 += I2; tot4 += I4
    print(f"[{lo:6d},{hi:6d}):  {I2/X:8.4f}   {bump/X:8.4f}   {I4/(X**2*L**2):8.4f}   {meas:.4f}   {I4*meas/I2**2:.3f}")
print(f"totals: ∫|S|^2/X={tot2/X:.4f}  ∫|S|^4/(X^2 ln^2 X)={tot4/(X**2*L**2):.4f}")
# fluctuating mass estimate and the prediction 2*(fluct mass)^2 for Σ_{h≠0} E^2
fl = sumL2 - X*np.sum(mu[1:int(X**.5)+1]**2/phi[1:int(X**.5)+1])
print(f"fluctuating L2 mass F := ΣΛ^2 - XΣ_{{q<=√X}}μ²/φ = {fl/X:.4f} X ;  2F^2/(X^2 ln^2 X) = {2*fl**2/(X**2*L**2):.4f}  (compare Σ_{{h≠0}}E^2/(X^2 ln^2X) = 2 x {{0.1145 (2^22), 0.1330 (2^26)}})")
