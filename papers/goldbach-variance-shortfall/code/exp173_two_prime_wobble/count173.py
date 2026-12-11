"""Exp 173 counts: per even N of each window, R_-(N) = sum_{n<=N} Lambda(n) Lambda(N+n) (pairs, exp 140's convention),
R_+(N) = sum_{n<N} Lambda(n) Lambda(N-n) (Goldbach, ordered), S = linear2.singular(1,1,N), D = linear2.D(1,1,sign,N);
at the split window also the four parts (odd n only): g_low/g_high = sum Lambda(n) Lambda(N-n) over n in [1,N/4) / [N/4,N/2),
p_low/p_high the same with Lambda(N+n). Writes counts173.tsv. Usage: python3 count173.py"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../lib'))
from primelab import provenance_line
from primelab import linear2
from model173 import WINDOWS, SPLIT_WINDOW

HERE = os.path.dirname(os.path.abspath(__file__))

if __name__ == '__main__':
    Hmax = max(H + W for H, W in WINDOWS.values())
    t0 = time.time(); linear2.build(2 * Hmax + 4)
    prov = provenance_line(); print(prov, f'# build in {time.time() - t0:.0f} s', flush=True)
    NV, NW = linear2.NV, linear2.NW
    with open(os.path.join(HERE, 'counts173.tsv'), 'w') as fo:
        fo.write(prov + '\n# window\tN\tR_pairs\tR_goldbach\tS\tD_pairs\tD_goldbach\tg_low\tg_high\tp_low\tp_high\n')
        for wkey, (H, W) in WINDOWS.items():
            Ns = np.arange(H, H + W, 2, dtype=np.int64)
            for N in Ns:
                N = int(N)
                k = np.searchsorted(NV, N, 'right'); n = NV[:k]; w = NW[:k]
                Rp = float((w * linear2.lam_of(N + n)).sum())
                kg = np.searchsorted(NV, N - 1, 'right'); ng = NV[:kg]; wg = NW[:kg]
                Rg = float((wg * linear2.lam_of(N - ng)).sum())
                S = linear2.singular(1, 1, N)
                parts = ['', '', '', '']
                if wkey == SPLIT_WINDOW:
                    odd = (n % 2 == 1)
                    q1, q2 = N // 4, N // 2
                    lo = odd & (n < q1); hi = odd & (n >= q1) & (n < q2)
                    parts = [float((w[lo] * linear2.lam_of(N - n[lo])).sum()), float((w[hi] * linear2.lam_of(N - n[hi])).sum()),
                             float((w[lo] * linear2.lam_of(N + n[lo])).sum()), float((w[hi] * linear2.lam_of(N + n[hi])).sum())]
                    parts = [f'{x:.6f}' for x in parts]
                fo.write(f'{wkey}\t{N}\t{Rp:.6f}\t{Rg:.6f}\t{S:.12f}\t{linear2.D(1, 1, -1, N):.6f}\t{linear2.D(1, 1, 1, N):.6f}\t'
                         + '\t'.join(parts) + '\n')
            print(f'{wkey}: {len(Ns)} N done ({time.time() - t0:.0f} s)', flush=True)
