"""Tests for primelab.pcblocks (exp 215's all-gap N-block runner, moved by exp 216)."""
import numpy as np
from primelab.pcblocks import all_gaps_blocks
from primelab.paracount import Tables
from primelab.bsample import DEDGES

def test_blocks_sum_to_unblocked_and_diag():
    N1, N2, z = 10 ** 4, 2 * 10 ** 4, 13
    acc, dg, db = all_gaps_blocks(N1, N2, z, 2, nblk=5)
    T = Tables(N2, z)
    ref = sum(T.run(int(g), 0, N1, N2, dedges=DEDGES) for g in range(2, N2 // 2 + 1, 2))
    assert np.allclose(acc.sum(0), ref, rtol=1e-12, atol=1e-6)
    assert abs(db.sum() / dg - 1) < 1e-12

def test_custom_dedges_same_total():
    N1, N2, z = 10 ** 4, 2 * 10 ** 4, 13
    a1, _, _ = all_gaps_blocks(N1, N2, z, 2, nblk=4)
    de = np.array([0, 30, 1000, 3000, 6000, 10000])
    a2, _, _ = all_gaps_blocks(N1, N2, z, 2, nblk=4, dedges=de)
    assert np.allclose(a1.sum(axis=2), a2.sum(axis=2), rtol=1e-12, atol=1e-6)

def test_gap_subsets_partition():
    from primelab.pcblocks import gap_subset_blocks
    N1, N2, z = 10 ** 4, 2 * 10 ** 4, 13
    a1, _, _ = all_gaps_blocks(N1, N2, z, 2, nblk=4)
    gs = np.arange(2, N2 // 2 + 1, 2); T = Tables(N2, z)
    a2 = sum(gap_subset_blocks(N1, N2, z, 2, gs[k::3], nblk=4, T=T) for k in range(3))
    assert np.allclose(a1, a2, rtol=1e-12, atol=1e-6)

def test_checkpointed_blocks_resume(tmp_path):
    from primelab.pcblocks import checkpointed_blocks, gap_subset_blocks
    N1, N2, z = 10 ** 4, 2 * 10 ** 4, 13
    a1, d1, b1 = all_gaps_blocks(N1, N2, z, 2, nblk=4)
    ck = str(tmp_path / 'ck.npz'); gs = np.arange(2, N2 // 2 + 1, 2)
    part = gap_subset_blocks(N1, N2, z, 2, gs[0::3], nblk=4)            # simulate an interrupted run after chunk 0
    np.savez(ck, acc=part, done=np.array([0]), provenance='p')
    a2, d2, b2 = checkpointed_blocks(N1, N2, z, 2, ck, 'p', nchunk=3, nblk=4, log=lambda s: None)
    assert np.allclose(a1, a2, rtol=1e-12, atol=1e-6) and abs(d1 - d2) < 1e-6 * d1 and np.allclose(b1, b2)
    import os; assert not os.path.exists(ck)

def test_checkpointed_blocks_refuses_other_params(tmp_path):
    import pytest
    from primelab.pcblocks import checkpointed_blocks
    N1, N2, z = 10 ** 4, 2 * 10 ** 4, 13; ck = str(tmp_path / 'ck.npz')
    from primelab.bsample import DEDGES
    params = np.concatenate([[N1, N2, z, 3, 4], np.asarray(DEDGES, np.int64)]).astype(np.int64)
    np.savez(ck, acc=np.zeros(1), done=np.array([0]), provenance='p', params=params)
    with pytest.raises(AssertionError):
        checkpointed_blocks(N1, N2, z, 2, ck, 'p', nchunk=4, nblk=4, log=lambda s: None)
