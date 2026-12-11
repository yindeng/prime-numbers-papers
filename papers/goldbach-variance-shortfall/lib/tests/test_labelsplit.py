"""Tests for primelab.labelsplit (moved from exp190 split190.py): the within- and between-label parts sum to primelab.offsets.one
(data, model and diagonal), as in exp 190's check190.py."""
import numpy as np
from primelab.shifted import Setup
from primelab.offsets import one
from primelab.labelsplit import labels190, split

def test_split_sums_to_one():
    st = Setup(60000)
    for step, nl in ((0, 2), (6, 2), (30, 3)):
        lab = labels190(step, nl, 30002)
        for kind in ('sum', 'diff'):
            for n in (40006, 40013):
                Wd, Btd, Wm, Btm, dg = split(st, lab, step, nl, kind, n)
                e2, model, diag, _, _ = one(st, step * lab, kind, n)
                assert abs((Wm + Btm) / model - 1) < 1e-9 and abs(dg / diag - 1) < 1e-12
                assert abs((Wd + Btd) - e2) <= 1e-9 * max(e2, 1.0)

def test_labels_seeded():
    a = labels190(6, 2, 1000); b = labels190(6, 2, 1000)
    assert (a == b).all() and set(np.unique(a)) == {0, 1} and (labels190(0, 1, 10) == 0).all()
