"""Exp 193 grading. Usage: python3 grade193.py TAG [--blocks]. Packs run193_TAG?.npz into 200 blocks per configuration
(run193_TAG_blocks.npz, committed) and grades. Dc = (model_z - E[E^2 | fixed slots])/diag with its within (W) and between (Bt)
parts. Real reference: exp 190's committed blocks (data), first 200 of 400 = n 240003..300002. Joint 20-group jackknife.
-> grade193_TAG_out.txt"""
import os, sys, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
NB, NG = 200, 20

def load(tag):
    out = {}
    for f in sorted(glob.glob(os.path.join(HERE, f'run193_{tag}?.npz'))):
        d = np.load(f)
        for k in d.files:
            if k[0] == 'T': R = d[k]; out[k] = R.reshape(NB, -1, R.shape[1]).sum(1)
        out['provenance'] = str(d['provenance'])
    np.savez(os.path.join(HERE, f'run193_{tag}_blocks.npz'), **out)
    return out

def jk(B, c):
    G = B.reshape(NG, -1, B.shape[1]).sum(1); T = G.sum(0)
    f = lambda t: np.array([(t[2] + t[3] - t[c[0]] - t[c[1]]) / t[4], (t[2] - t[c[0]]) / t[4], (t[3] - t[c[1]]) / t[4]])
    return f(T), np.array([f(T - G[i]) for i in range(NG)])
def se(J): return np.sqrt((NG - 1) * J.var(0))

if __name__ == '__main__':
    tag = sys.argv[1]
    d = dict(np.load(os.path.join(HERE, f'run193_{tag}_blocks.npz'))) if '--blocks' in sys.argv else load(tag)
    prov = str(d.pop('provenance'))
    real = np.load(os.path.join(HERE, '../exp190_flip_decomposition/run190_reg_blocks.npz'))
    lines = [prov, 'n 240003..300002 (60000 per configuration), z = 13, actual primes as fixed slots; Dc = (model_z - cond)/diag']
    def say(s): print(s); lines.append(s)
    V = {}
    for k in ('sum_0_2', 'sum_6_2'):
        v, J = jk(real[k][:NB], (0, 1)); V['real_' + k] = (v, J); s = se(J)
        say(f'real primes {k:8s} (full formula, measured)  D {v[0]:+.5f} +- {s[0]:.5f}  (W {v[1]:+.5f} +- {s[1]:.5f}, Bt {v[2]:+.5f} +- {s[2]:.5f})')
    for k in sorted(d, key=lambda s: (int(s.split('_')[0][1:]), s)):
        v, J = jk(d[k], (5, 6)); V[k] = (v, J); s = se(J)
        say(f'zeros dial {k:16s} Dc {v[0]:+.5f} +- {s[0]:.5f}  (W {v[1]:+.5f} +- {s[1]:.5f}, Bt {v[2]:+.5f} +- {s[2]:.5f})')
    if tag == 'reg':
        dv, dJ = V['real_sum_0_2']; d0 = dv[0]
        p1 = all(abs(V[k][0][i]) <= max(2 * se(V[k][1])[i], 1e-3) for k in ('T0_sum_0_2', 'T0_sum_6_2') for i in range(3))
        say(f'P1 control T = 0 (exp 192 hybrid), Goldbach and step 6: Dc, W, Bt within 2 se (or 0.001) of 0: {"pass" if p1 else "FAIL"}')
        p2 = all(V[k][0][0] > 3 * se(V[k][1])[0] for k in ('T100_sum_0_2', 'T1000_sum_0_2', 'T3000_sum_0_2'))
        say(f'P2 smooth zeros (T = 100, 1000, 3000) give a shortfall: Dc > 3 se in all three: {"pass" if p2 else "FAIL"}')
        Jz = (V['T1000_sum_0_2'][1][:, 0] + V['T3000_sum_0_2'][1][:, 0]) / 2; Dz = (V['T1000_sum_0_2'][0][0] + V['T3000_sum_0_2'][0][0]) / 2
        sz = float(np.sqrt((NG - 1) * Jz.var())); sdz = float(np.sqrt((NG - 1) * (dJ[:, 0] - Jz).var()))
        dec = ('zeros explain it' if Dz >= 0.75 * d0 and abs(d0 - Dz) <= 2 * sdz else
               'partial' if Dz > 3 * sz and Dz < 0.75 * d0 and d0 - Dz > 3 * sdz else
               'no' if Dz <= 2 * sz else 'undecided')
        say(f'P3 (decision) Dz = mean Dc(T = 1000, 3000) = {Dz:+.5f} +- {sz:.5f} = {Dz / d0:.2f} of d = {d0:+.5f}; d - Dz = {d0 - Dz:+.5f} +- {sdz:.5f} -> {dec}')
        ok4 = []
        for T in (1000, 3000):
            a, b = V[f'T{T}_sum_6_2'], V[f'T{T}_sum_0_2']; diff = a[0][2] - b[0][2]; sdf = float(np.sqrt((NG - 1) * (a[1][:, 2] - b[1][:, 2]).var()))
            ok4.append(abs(diff) <= 3 * sdf); say(f'   T = {T}: step-6 between minus Goldbach between = {diff:+.5f} +- {sdf:.5f}')
        rv = V['real_sum_6_2'][0][2] - V['real_sum_0_2'][0][2]
        say(f'P4 no flip from smooth zeros (step-6 between = Goldbach between within 3 se at T = 1000, 3000): {"pass" if all(ok4) else "FAIL"} '
            f'(real primes: {rv:+.5f})')
        a, b = V['T10000_sum_0_2'], V['T1000_sum_0_2']; diff = a[0][0] - b[0][0]; sdf = float(np.sqrt((NG - 1) * (a[1][:, 0] - b[1][:, 0]).var()))
        say(f'P5 finer zeros keep it: Dc(T = 10000) - Dc(T = 1000) = {diff:+.5f} +- {sdf:.5f} >= -2 se: {"pass" if diff >= -2 * sdf else "FAIL"}')
    open(os.path.join(HERE, f'grade193_{tag}_out.txt'), 'w').write('\n'.join(lines) + '\n')
