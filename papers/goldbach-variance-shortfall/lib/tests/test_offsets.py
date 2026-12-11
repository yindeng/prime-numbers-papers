"""Tests for primelab.offsets (moved from exp188 off188.py): at c = 0 the offset model equals primelab.shifted.window; with random
offsets every model term equals direct loops (as in exp 188's check188.py)."""
import math
from collections import Counter
import numpy as np
from primelab.shifted import Setup, window, Lmax
from primelab.offsets import offsets, one

def test_zero_offsets_equal_shifted_window():
    st = Setup(60000); z = offsets('Z', 0, 30000)
    for kind in ('sum', 'diff'):
        for n in (40006, 40013):
            d = window(st, 1.0, kind, n, 1); e2, model, diag, sp, parts = one(st, z, kind, n)
            assert abs(model / d['model'] - 1) < 1e-9 and abs(diag / d['diag'] - 1) < 1e-12
            assert abs(e2 - d['meas']) <= 1e-9 * max(d['meas'], 1.0)

def test_random_offset_terms_vs_direct_loops():
    st = Setup(20000)
    for arm, K in (('A', 3), ('B30', 2)):
        c = offsets(arm, K, 5000)
        for kind in ('sum', 'diff'):
            n = 1506
            L = Lmax(n, 1.0, kind); k = np.searchsorted(st.PV, L, 'right'); P, w = st.PV[:k], st.PW[:k]
            cp = c[P]; mp = (n + cp - P) if kind == 'sum' else (n + cp + P)
            off = sum(w[i] * w[j] * (math.log(mp[i]) if mp[i] == mp[j] else st.Sg[abs(int(mp[i] - mp[j]))])
                      for i in range(len(P)) for j in range(len(P)) if i != j)
            ci = c[1:L + 1]
            cross = sum(w[i] * sum(st.X[abs(int(cc - cp[i] + (P[i] if kind == 'sum' else -P[i])))] for cc in ci)
                        for i in range(len(P)))
            cc_ = Counter(ci.tolist()); const = sum(na * nb * st.G(int(a - b)) for a, na in cc_.items() for b, nb in cc_.items())
            _, model, diag, _, parts = one(st, c, kind, n)
            assert abs(parts[1] / off - 1) < 1e-9 and abs(parts[2] / cross - 1) < 1e-9 and abs(parts[3] / const - 1) < 1e-9
