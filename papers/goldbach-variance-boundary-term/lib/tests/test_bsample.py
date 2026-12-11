"""Tests for primelab.bsample (moved from exp209 run209.py / grade209.py): the gap sample reproduces exp 209's recorded
sample sizes, the pooled accumulation equals a direct per-gap sum, and b_parts reproduces exp 209's recorded B."""
import os
import numpy as np
import pytest
from primelab.paracount import Tables, I
from primelab.bsample import sample_gaps, run_sample, b_parts, b_num, DEDGES, NG

HERE = os.path.dirname(os.path.abspath(__file__))
EXP209 = os.path.join(HERE, '../../code/exp209_b_height')

def test_sample_matches_exp209_logs():
    # run209_r13a.log: "100174 gaps of 500000"; run209_r13c.log: "99600 gaps of 5000000"
    gs, gr, n = sample_gaps(2000000, 0.2, 2094)
    assert (len(gs), n) == (100174, 500000)
    assert gs.min() >= 2 and gs.max() <= 1000000 and np.all(gs % 2 == 0) and gr.max() < NG
    gs, gr, n = sample_gaps(20000000, 0.02, 2096)
    assert (len(gs), n) == (99600, 5000000)
    a, b, _ = sample_gaps(2000000, 0.2, 2094); assert np.array_equal(a, sample_gaps(2000000, 0.2, 2094)[0])

def test_run_sample_equals_direct_sum():
    N1, N2, z = 3000, 3400, 13
    T = Tables(N2, z, Lgen=10 ** 6)
    gs, gr, _ = sample_gaps(N2, 0.3, 7, ng=5)
    seen = []
    acc = run_sample(T, N1, N2, gs, gr, 2, ng=5, every=1, on_checkpoint=lambda a, d, n, g: seen.append((d, n, g)))
    ref = np.zeros_like(acc)
    for g, k in zip(gs, gr):
        ref[k] += T.run(int(g), 0, N1, N2, dedges=DEDGES)
    assert np.allclose(acc, ref, rtol=1e-12, atol=0)
    assert seen[-1] == (len(seen), len(seen), len(gs))

@pytest.mark.skipif(not os.path.exists(os.path.join(EXP209, 'run209_r13a.npz')), reason='exp 209 output not present')
def test_b_parts_reproduces_exp209():
    z = np.load(os.path.join(EXP209, 'run209_r13a.npz'))
    p = b_parts(z)
    # grade209_reg13_out.txt: TOTAL +0.02598 ± 0.00015, UP +0.00897 ± 0.00008
    assert abs(p['TOTAL'][0][0] - 0.02598) < 5e-6 and abs(p['TOTAL'][0][1] - 0.00015) < 5e-6
    assert abs(p['UP'][0][0] - 0.00897) < 5e-6 and abs(p['UP'][0][1] - 0.00008) < 5e-6
    assert np.isnan(p['UP'][1][0])
