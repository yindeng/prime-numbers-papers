import numpy as np
from primelab.coinnull import null_stats


def test_exp295_recorded_percentiles():
    # exp295 grade295_out.txt: coin-null sd percentiles 5/50/95 for its 81 checkpoints in [1e9, 1e11] were 0.379 0.625 1.064;
    # the same quantities for a geometric grid of 81 points, 40 per decade, reproduce them (seed 1, 4000 sims)
    xs = 1e9 * 10 ** (np.arange(81) / 40)
    sd, mn = null_stats(xs)
    p = np.percentile(sd, [5, 50, 95])
    assert np.allclose(p, [0.379, 0.625, 1.064], atol=0.01)
    assert abs(mn.mean()) < 0.05
