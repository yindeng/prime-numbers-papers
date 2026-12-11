"""Exp 197 grading. Usage: python3 grade197.py TAG. Reads run197_TAG*.npz (several files pooled), 100 blocks of the sorted n,
20-group jackknife. Per family: centred D_c = (model_c - meas_c)/diag_c and uncentred D_u = (model_u - meas_u)/diag_c
(> 0: Goldbach's direction); gaps G - P with a joint jackknife. -> run197_TAG_blocks.npz, grade197_TAG_out.txt; for TAG reg
also the registered P1-P3 (pred197.txt)."""
import os, sys, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
NB, NG = 100, 20

def load(tag):
    G, P, N, prov = [], [], [], set()
    for f in sorted(glob.glob(os.path.join(HERE, f'run197_{tag}*.npz'))):
        if f.endswith('_blocks.npz'): continue
        d = np.load(f); m = len(d['G']); G.append(d['G']); P.append(d['P'][:m]); N.append(d['n'][:m]); prov.add(str(d['provenance']))
    G, P, N = np.concatenate(G), np.concatenate(P), np.concatenate(N); o = np.argsort(N)
    return G[o], P[o], N[o], '; '.join(sorted(prov))

def stats(t):
    g, p = t[:5], t[5:]
    Dc = lambda x: (x[1] - x[0]) / x[2]; Du = lambda x: (x[4] - x[3]) / x[2]
    return np.array([Dc(g), Du(g), Dc(p), Du(p), Dc(g) - Dc(p), Du(g) - Du(p), Dc(g) - Du(g), Dc(p) - Du(p)])

if __name__ == '__main__':
    tag = sys.argv[1]; G, P, N, prov = load(tag)
    m = len(G) // NB * NB; B = np.concatenate([G[:m], P[:m]], 1).reshape(NB, -1, 10).sum(1)
    np.savez(os.path.join(HERE, f'run197_{tag}_blocks.npz'), B=B, n=np.array([N[0], N[m - 1], m]), provenance=prov)
    Gr = B.reshape(NG, -1, 10).sum(1); T = Gr.sum(0); v = stats(T)
    J = np.array([stats(T - Gr[i]) for i in range(NG)]); s = np.sqrt((NG - 1) * J.var(0))
    lines = [prov]
    def say(x): print(x); lines.append(x)
    names = ['Goldbach centred D_c', 'Goldbach uncentred D_u', 'pairs (0,1/2] centred D_c', 'pairs (0,1/2] uncentred D_u',
             'gap centred (G - P)', 'gap uncentred (G - P)', 'Goldbach: centring effect', 'pairs: centring effect']
    say(f'n = {m} random even n in {N[0]}..{N[m - 1]}')
    for k, nm in enumerate(names): say(f'{nm:28s} {v[k]:+.5f} +- {s[k]:.5f}')
    if tag == 'reg':
        gc, gu = v[4], v[5]; sc = s[4]
        say(f'P1 (uncentred reproduces exp 196 at 1e6: Goldbach D_u within 2 se of +0.0292 +- 0.0047): '
            + ('pass' if abs(v[1] - 0.0292) <= 2 * np.hypot(s[1], 0.0047) else 'FAIL'))
        dec = ('survives' if (gc >= gu / 2 and gc > 3 * sc) else ('removed' if gc + 2 * sc < gu / 3 else 'partial'))
        say(f'P2 (decision): centred gap {gc:+.5f} +- {sc:.5f} vs uncentred gap {gu:+.5f}: {dec}')
        say(f'P3 (pairs centred within 2 se of 0): ' + ('pass' if abs(v[2]) <= 2 * s[2] else 'FAIL'))
        say(f'P4 (descriptive): centring moves Goldbach by {v[6]:+.5f} +- {s[6]:.5f} and pairs by {v[7]:+.5f} +- {s[7]:.5f}')
    open(os.path.join(HERE, f'grade197_{tag}_out.txt'), 'w').write('\n'.join(lines) + '\n')
