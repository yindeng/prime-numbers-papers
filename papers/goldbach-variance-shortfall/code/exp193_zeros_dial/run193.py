"""Exp 193 runs. Usage: python3 run193.py TAG H0 NK Z CONFIGS(comma, T:kind:step:nl; T = 0 is exp 192's hybrid).
Fixed slots: the actual primes (Lambda over odd prime powers, primelab.shifted.Setup). Varying slots: mean and
variance from zdens193.mu_var (the sieve fakes rescaled to the primes' density seen through zeros up to ~T; T = 0 is exp 192).
T = -1: the actual primes (measured E^2 in the cond columns), the T -> infinity end; with Z = 0 the model is the full formula. Model: exp 173's formula with Euler products over l <= z (primelab.fakeprimes.FakeSetup).
-> run193_TAG.npz, per-n rows (0, 0, W_model, Bt_model, diag, W_cond, Bt_cond); Dc = (model - cond)/diag.
Labels are exp 190's (primelab.labelsplit.labels190). Not committed; grade193.py packs blocks."""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup
from primelab.sieve import mangoldt_upto
from primelab.labelsplit import labels190, split
from primelab.fakeprimes import FakeSetup, cond
from zdens193 import mu_var

if __name__ == '__main__':
    tag, H0, NK, z = sys.argv[1], int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4])
    prov = provenance_line(); print(prov, flush=True); t0 = time.time()
    Ntop = H0 + NK + 3000; real = Setup(Ntop); lam = None
    res = {'provenance': prov, 'n0': np.arange(H0, H0 + NK), 'z': z}
    for T, kind, step, nl in (c.split(':') for c in sys.argv[5].split(',')):
        T, step, nl = float(T), int(step), int(nl)
        lab = labels190(step, nl, Ntop // 2 + 2); key = f'T{int(T)}_{kind}_{step}_{nl}'
        if T < 0:                                                       # actual primes: model_z vs measured E^2
            st = real if z == 0 else FakeSetup(Ntop, z, 0)                  # Z = 0: the full formula (all l)
            if z: st.PV, st.PW, st.lam = real.PV, real.PW, real.lam
            R = []
            for n in range(H0, H0 + NK):
                r = split(st, lab, step, nl, kind, n); R.append((0.0, 0.0) + r[2:5] + r[0:2])
            R = np.array(R); res[key] = R; Wm, Btm, dg, Wc, Btc = R.sum(0)[2:]
            print(f'{key:16s} Dmeas(real primes, model_z) {(Wm + Btm - Wc - Btc) / dg:+.5f}  ({time.time() - t0:.0f} s)', flush=True)
            np.savez(os.path.join(HERE, f'run193_{tag}.npz'), **res); continue
        st = FakeSetup(Ntop, z, 0); st.PV, st.PW = real.PV, real.PW
        if T > 0:
            if lam is None: lam = mangoldt_upto(int(1.6 * Ntop * 1.1) + 100)
            mlo, mhi = H0 // 2 - 10, len(st.mu) - 1
            mhi = min(mhi, int((len(lam) - 3) / np.exp(8.0 / T)))
        else: mlo, mhi = H0 // 2 - 10, len(st.mu) - 1
        st.mu, st.v = st.mu.copy(), st.v.copy()
        st.mu[mlo:mhi + 1], st.v[mlo:mhi + 1] = mu_var(st.cz, st.mu > 0, lam if T > 0 else None, T, mlo, mhi)
        R = []
        for n in range(H0, H0 + NK):
            r = split(st, lab, step, nl, kind, n); R.append((0.0, 0.0) + r[2:5] + cond(st, lab, step, nl, kind, n))
        R = np.array(R); res[key] = R
        Wm, Btm, dg, Wc, Btc = R.sum(0)[2:]
        print(f'{key:16s} Dc {(Wm + Btm - Wc - Btc) / dg:+.5f} (W {(Wm - Wc) / dg:+.5f} Bt {(Btm - Btc) / dg:+.5f})  ({time.time() - t0:.0f} s)', flush=True)
        np.savez(os.path.join(HERE, f'run193_{tag}.npz'), **res)
