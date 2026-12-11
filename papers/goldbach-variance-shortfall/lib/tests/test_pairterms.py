import math
import numpy as np
from primelab.pairterms import slice_terms
from primelab.sieve import mangoldt_upto
from primelab.paracount import muz_table
from primelab.hlspec import pair_tables

def brute(N1, N2, z, regions, dedges):
    M = N2 + 10; lam = mangoldt_upto(M).copy(); lam[0::2] = 0; mu = muz_table(M, z); d = lam - mu; d[0::2] = 0
    c, S2 = pair_tables(N2 // 4 + 2, z); nb = len(dedges) - 1
    far = {r: np.zeros(nb) for r in regions}; near = {r: np.zeros(nb) for r in regions}
    for N in range(N1, N2, 2):
        for r, (a, b) in regions.items():
            for x in range(3, N // 2, 2):
                if not (a * N <= x < b * N): continue
                for g in range(2, N, 2):
                    m = N - x - g
                    if 2 * m <= N: break
                    bi = np.searchsorted(dedges, g, side='left') - 1
                    if bi < 0 or bi >= nb: continue
                    k = g // 2
                    far[r][bi] += S2[k] * (d[m] * d[m + g] - c[k])
                    near[r][bi] += c[k] * (lam[x] * lam[x + g] - S2[k])
    return far, near

def test_slice_terms_exact_with_one_N_per_slice():
    N1, N2, z = 200, 240, 5
    reg = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}; de = np.array([0, 10, 40, 120])
    out = slice_terms(N1, N2, z, reg, de, np.arange(N1, N2 + 1, 2))
    f, n = brute(N1, N2, z, reg, de)
    for r in reg:
        assert np.allclose(out['far'][r].sum(0), f[r], rtol=1e-9, atol=1e-6)
        assert np.allclose(out['near'][r].sum(0), n[r], rtol=1e-9, atol=1e-6)
    assert out['weight'].sum() == (N2 - N1) // 2

def test_block_terms_matches_slice_terms_on_its_blocks():
    from primelab.pairterms import block_terms
    N1, N2, z = 200, 280, 5                      # W = 40, 2 blocks; S = 1 slice per block
    reg = {'TOTAL': (0.0, 0.5), 'UP': (0.3, 0.5)}; de = np.array([0, 10, 40, 140])
    bt = block_terms(N1, N2, z, reg, de, nblk=2, S=1)
    st = slice_terms(N1, N2, z, reg, de, np.array([200, 240, 280]))
    for part in ('far', 'near'):
        for r in reg:
            assert np.allclose(bt[f'{part}_{r}'], st[part][r])
    assert bt['nN_block'].tolist() == [20, 20]
    # S = 2 per block refines each block; summed per block it treats each half-block at its own mean N
    bt2 = block_terms(N1, N2, z, reg, de, nblk=2, S=2)
    st2 = slice_terms(N1, N2, z, reg, de, np.array([200, 220, 240, 260, 280]))
    assert np.allclose(bt2['far_TOTAL'][0], st2['far']['TOTAL'][:2].sum(0))
    assert np.allclose(bt2['near_UP'][1], st2['near']['UP'][2:].sum(0))

def test_band_accounting_formulas_and_jackknife():
    from primelab.pairterms import band_accounting
    rng = np.random.default_rng(1); nb, nd = 5, 3
    m4, q, m173 = rng.normal(size=(nb, nd)), rng.normal(size=(nb, nd)), rng.normal(size=(nb, nd))
    far, near = rng.normal(size=(nb, nd)), rng.normal(size=(nb, nd)); db = rng.uniform(1, 2, nb)
    o = band_accounting(m4, q, m173, db, far, near); dg = db.sum()
    assert np.allclose(o['D173'], 2 * (m173 - q).sum(0) / dg)
    assert np.allclose(o['B'], 2 * (m173 - m4).sum(0) / dg)
    assert np.allclose(o['D4'], o['D173'] - o['B'])
    assert np.allclose(o['far'], -2 * far.sum(0) / dg) and np.allclose(o['near'], -2 * near.sum(0) / dg)
    assert np.allclose(o['R'], o['D4'] - o['far'] - o['near'])
    # jackknife of the all-d remainder by an explicit loop
    Rn = (2 * (m4 - q) + 2 * far + 2 * near).sum(1); th = [(Rn.sum() - Rn[b]) / (dg - db[b]) for b in range(nb)]
    th = np.array(th); se = np.sqrt((nb - 1) / nb * ((th - th.mean()) ** 2).sum())
    assert np.isclose(o['se_R_all'], se)
