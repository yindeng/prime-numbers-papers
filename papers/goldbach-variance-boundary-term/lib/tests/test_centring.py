from primelab.shifted import Setup
from primelab.centring import Tables, cent

# reference values from exp 197's cent197.py (commit 7ea4b4b), before the move
REF = [(20000, 'G', 404999.6946192632, 249698.33662432432, 1379018.2600053845),
       (20002, 'P', 259420.29528436737, 281043.2542414665, 1117555.4815761927),
       (21000, 'G', 654514.3404240548, 280631.15815091133, 3516498.4557960974),
       (23100, 'P', 61498.822962996936, 529766.2370700836, 4620595.760894884),
       (24576, 'G', 44609.86654722586, 435613.74118733406, 2654152.4128279574)]

def _tables():
    st = Setup(int(1.5 * 30000 / 1.6) + 1000)
    return Tables(st, 30000 // 2 + 10)

def test_cent_matches_exp197():
    T = _tables()
    for n, k, meas, model, diag in REF:
        c = cent(T, n, k)
        assert abs(c['meas'] - meas) < 1e-9 * diag
        assert abs(c['model'] - model) < 1e-9 * diag
        assert abs(c['diag'] - diag) < 1e-9 * diag

def test_profile_sums_to_cent():
    import numpy as np
    from primelab.centring import cent_profile
    T = _tables()
    edges = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 6])
    for n, k in ((20000, 'G'), (20002, 'P'), (21000, 'G'), (23102, 'G'), (24576, 'P')):
        c = cent(T, n, k); p = cent_profile(T, n, k, edges)
        assert abs(p['meas_diag'] + p['meas_off'].sum() - c['meas']) < 1e-8 * c['diag']
        assert abs(p['model_diag'] + p['model_off'].sum() - c['model']) < 1e-8 * c['diag']

def test_profile2_sums_to_profile():
    import numpy as np
    from primelab.centring import cent_profile, cent_profile2
    T = _tables()
    edges = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 6]); xedges = [0, 0.1, 0.2, 0.3, 0.4, 0.5]
    for n, k in ((20000, 'G'), (20002, 'P'), (21000, 'G'), (23102, 'G'), (24576, 'P')):
        p = cent_profile(T, n, k, edges); q = cent_profile2(T, n, k, edges, xedges)
        assert q['meas_off'].shape == (5, len(edges) - 1)
        assert np.abs(q['meas_off'].sum(0) - p['meas_off']).max() < 1e-9 * p['diag']
        assert np.abs(q['model_off'].sum(0) - p['model_off']).max() < 1e-9 * p['diag']
        assert q['meas_diag'] == p['meas_diag'] and q['model_diag'] == p['model_diag']

def test_profile2_partial_bands():
    import numpy as np
    from primelab.centring import cent_profile2
    T = _tables()
    edges = np.array([0, 2, 6, 30, 100, 300, 1000, 3000, 10 ** 6])
    for n, k in ((20002, 'G'), (20002, 'P'), (24576, 'P')):
        full = cent_profile2(T, n, k, edges, [0, 0.1, 0.2, 0.3, 0.4, 0.5])
        part = cent_profile2(T, n, k, edges, [0.3, 0.4, 0.5])
        part2 = cent_profile2(T, n, k, edges, [0.0, 0.1, 0.2])
        for key in ('meas_off', 'model_off'):
            assert np.abs(part[key] - full[key][3:]).max() < 1e-9 * full['diag']
            assert np.abs(part2[key] - full[key][:2]).max() < 1e-9 * full['diag']

