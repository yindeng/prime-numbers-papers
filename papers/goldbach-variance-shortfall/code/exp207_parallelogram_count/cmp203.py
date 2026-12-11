"""Exp 207: exp 203's centred statistic (primelab.centring.cent_profile2, exp 197's per-N conditional centring) on random
even N in a band, Goldbach only, for comparison with this experiment's z-centred shape sums on the same band.
Usage: python3 cmp203.py TAG LO HI NS SEED NPROC -> cmp203_TAG_out.txt (UP/LOW/TOTAL D with a 20-group jackknife)."""
import os, sys
import numpy as np
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../lib'))
from primelab import provenance_line
from primelab.shifted import Setup
from primelab.centring import Tables, cent_profile2

EDGES = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 4, 3 * 10 ** 4, 10 ** 5, 3 * 10 ** 5, 10 ** 6])
XEDGES = np.array([0, 0.1, 0.2, 0.3, 0.4, 0.5])
T = None
def one(n):
    p = cent_profile2(T, int(n), 'G', EDGES, XEDGES)
    return np.concatenate([[p['meas_diag'], p['model_diag'], p['diag']], p['meas_off'].ravel(), p['model_off'].ravel()])

if __name__ == '__main__':
    tag, LO, HI, NS, seed, npr = sys.argv[1], int(float(sys.argv[2])), int(float(sys.argv[3])), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    prov = provenance_line()
    rng = np.random.default_rng(seed)
    ns = 2 * np.sort(rng.choice(np.arange((LO + 1) // 2, HI // 2), NS, replace=False))
    st = Setup(int(1.5 * HI / 1.6) + 1000); T = Tables(st, HI // 2 + 10)
    with Pool(npr) as pool: R = np.array(pool.map(one, ns, chunksize=8))
    K = (R.shape[1] - 3) // 2; mo = R[:, 3:3 + K].reshape(-1, 5, 12); mm = R[:, 3 + K:].reshape(-1, 5, 12)
    G = 20; grp = np.arange(len(ns)) * G // len(ns)
    out = open(os.path.join(HERE, f'cmp203_{tag}_out.txt'), 'w')
    out.write(f'{prov}\n{NS} random even N in [{LO}, {HI}), seed {seed}; exp 203 statistic (cent_profile2), Goldbach\n')
    for name, sel in (('TOTAL', slice(0, 5)), ('UP', slice(3, 5)), ('LOW', slice(0, 3)), ('[.3,.4)', slice(3, 4))):
        num = (mm[:, sel] - mo[:, sel]).sum((1, 2)); den = R[:, 2]
        if name == 'TOTAL': num = num + R[:, 1] - R[:, 0]
        a = np.array([num[grp == g].sum() for g in range(G)]); b = np.array([den[grp == g].sum() for g in range(G)])
        th = a.sum() / b.sum(); t = np.array([(a.sum() - a[j]) / (b.sum() - b[j]) for j in range(G)])
        se = np.sqrt((G - 1) / G * ((t - t.mean()) ** 2).sum())
        out.write(f'{name:8s} D = {th:+.4f} ± {se:.4f}\n')
    out.close(); print(open(os.path.join(HERE, f'cmp203_{tag}_out.txt')).read())
