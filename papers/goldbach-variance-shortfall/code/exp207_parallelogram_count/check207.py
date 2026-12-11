"""Exp 207 checks (writes check207_out.txt).
1. Local densities from para207.c (S4 and the centred combination m4 per shape) against brute-force Euler products and
   exp 177's S4 (primelab.parallelogram, moved from exp 177).
2. Identity: the region off-diagonals summed over every even N in [N1, N2), computed per N (FFT cross-correlation by
   band of p/N, binned by d, as in primelab.centring.cent_profile2) and from parallelogram shapes (para207.c), for the
   uncentred count (RAW) and the z-centred one (Q). They must agree to rounding.
3. Exp 173's model off-diagonal as "actual near pair x HL far pair": the shape bookkeeping (S2N, M173) against the
   per-N sum with primelab.shifted.Setup's pair factor, and S2N summed over all cells at one N against
   primelab.shifted.window's off-diagonal part (exp 173's code).
4. The swapped reading (mode 1) on the same quadruples: RAW over all cells equals mode 0's RAW."""
import math, sys, time
import numpy as np
from common207 import Tables, BANDS, DEDGES, I, NSTAT, HERE
sys.path.insert(0, HERE + '/../../lib')
from primelab import provenance_line
from primelab.sieve import primes_upto
from primelab.parallelogram import tables as ptables, c4, s4_odd
from primelab.shifted import Setup, window

out = open(HERE + '/check207_out.txt', 'w')
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); out.write(s + '\n'); out.flush()
say(provenance_line())

def brute_local(g, o, z, L=10 ** 6):
    """16 prod_l s4 and the centred m4 by direct products over primes to L (no tail)."""
    lg = {4: 0.0, '3a': 0.0, '3b': 0.0, 2: 0.0}; small = 0.0
    for l in primes_upto(L)[1:]:
        l = int(l)
        def f(res, n):
            nu = len(set(r % l for r in res))
            return -math.inf if nu >= l else math.log1p(-nu / l) - n * math.log1p(-1 / l)
        if l <= z: small += f((0, g, o, g + o), 4)
        else:
            lg[4] += f((0, g, o, g + o), 4); lg['3a'] += f((0, g, o), 3); lg['3b'] += f((0, g, g + o), 3); lg[2] += f((0, g), 2)
    S4 = 16 * math.exp(small + lg[4])
    m4 = 16 * math.exp(small) * (math.exp(lg[4]) - math.exp(lg['3a']) - math.exp(lg['3b']) + math.exp(lg[2]))
    return S4, m4

# ---- 1. local densities
say('\n## 1. local densities: C (generic products to 1e6, no tail, like for like) vs brute force (primes to 1e6) and exp 177')
z = 100
T = Tables(40000, z, Lgen=10 ** 6, tail=False)   # generic products to 1e6, no tail: like for like with the brute force
A, B, Cf, F = ptables(80000); C4 = c4(10 ** 6)
worst = [0.0, 0.0, 0.0]
for g in (2, 6, 30, 210, 1002, 2310, 9998):
    r, m4o = T.run(g, 0, 10, 40000, full=False, m4len=12000)
    for o in (g + 2, g + 4, 2 * g, 3 * g, 2 * g + 6, 10010, 13860, 20000):
        if o >= 2 * m4o.shape[0] or o <= g: continue
        S4c, m4c = m4o[o // 2]
        S4b, m4b = brute_local(g, o, z)
        s177 = 16 * float(s4_odd(g, np.array([o]), A, B, Cf, C4)[0])
        worst[0] = max(worst[0], abs(S4c - S4b) / max(S4b, 1e-300) if S4b else abs(S4c))
        worst[1] = max(worst[1], abs(s177 - S4b) / max(S4b, 1e-300) if S4b else abs(s177))
        worst[2] = max(worst[2], abs(m4c - m4b) / max(abs(m4b), 1e-12))
say(f'max rel |S4_C - S4_brute| = {worst[0]:.2e};  max rel |S4_exp177 - S4_brute| = {worst[1]:.2e};  '
    f'max rel |m4_C - m4_brute| = {worst[2]:.2e}  (z = {z})')
# average of S4 over o reproduces S2^2 (CRT), here over a long o range as a sanity check
g = 30; r, m4o = T.run(g, 0, 10, 40000, full=False, m4len=19980)
o = np.arange(2 * (g // 2 + 1), 2 * 19980, 2); S4v = m4o[o // 2, 0]; m4v = m4o[o // 2, 1]
from primelab.linear2 import C2
S2g = 4 * C2 * 2.0 * (4.0 / 3.0)          # 4 C2 F(30), F(30) = (2/1)(4/3)
say(f'g = 30, o in (30, 4e4): mean S4 / S2(30)^2 = {S4v.mean() / S2g ** 2:.5f} (CRT average 1, less the secondary term)')

# ---- 2. identity on a small band
N1, N2 = 100000, 120000
say(f'\n## 2. identity: every even N in [{N1}, {N2}), cells = 10 bands of p/N x 12 d-bins')
z = 13; T = Tables(N2, z)
t0 = time.time()
shape = np.zeros((len(BANDS) - 1, len(DEDGES) - 1, NSTAT)); shape1 = np.zeros_like(shape)
for g in range(2, N2 // 2 + 2, 2):
    shape += T.run(g, 0, N1, N2)
for g in range(2, N2, 2):
    shape1 += T.run(g, 1, N1, N2)
say(f'shape bookkeeping: {time.time() - t0:.0f} s')
blk = np.zeros((4,) + shape.shape)
for g in range(2, N2 // 2 + 2, 2):
    blk += T.run(g, 0, N1, N2, nblk=4, full=(g % 40 == 0))
one = np.zeros_like(shape)
for g in range(40, N2 // 2 + 2, 40): one += T.run(g, 0, N1, N2, full=True)
say(f'N blocks: 4 blocks summed vs one block, all stats: max |diff| / max = '
    f'{np.abs(blk.sum(0)[..., :7] - shape[..., :7]).max() / np.abs(shape[..., :7]).max():.1e}; fully random pass (g = 0 mod 40): '
    f'{np.abs(blk.sum(0)[..., 7:] - one[..., 7:]).max() / np.abs(one[..., 7:]).max():.1e}')
st = Setup(int(N2 / 1.6) + 1000)
S2tab = 2.0 * st.Sg                       # exp 173 pair factor for even N: E over even N of Lambda Lambda = 2 * 2 C2 F(d)
# m173 per d from independent numpy products (z-truncated pair series)
Mtab = len(S2tab)
S2z = np.full(Mtab, 4.0)
for l in primes_upto(z)[1:]:
    l = int(l); S2z *= (1 - 2 / l) / (1 - 1 / l) ** 2; S2z[::l] *= ((1 - 1 / l) / (1 - 1 / l) ** 2) / ((1 - 2 / l) / (1 - 1 / l) ** 2)
m173tab = S2tab - S2z
from primelab.linear2 import C2 as C2exact
S2ex = 2.0 * 2 * C2exact * st.F; S2ex[1::2] = 0.0; S2ex[0] = 0.0   # same pair factor with the exact twin constant
m173ex = S2ex - S2z
t0 = time.time()
direct = np.zeros((len(BANDS) - 1, len(DEDGES) - 1, 6))      # RAW, Q, S2N, M173 (lib Setup tables), S2N, M173 (exact C2)
win_off = []
for n in range(N1, N2, 2):
    P = T.pp[T.pp < n / 2]; w = T.lam[P]; m = n - P
    lamv = T.lam[m]; dl = lamv - T.muz[m]
    band = np.searchsorted(BANDS * n, 1000 * P, side='right') - 1   # exact: BANDS[a] n <= 1000 p < BANDS[a+1] n
    D = int(P[-1] - P[0]); pos = P - int(P[0]); L = 1 << int(2 * D + 2).bit_length()
    def cross(vals_lo, vals_hi):
        Y = np.fft.rfft(np.bincount(pos, weights=vals_hi, minlength=D + 1), L)
        res = np.zeros((len(BANDS) - 1, D + 1))
        for a in range(len(BANDS) - 1):
            mk = band == a
            if not mk.any(): continue
            X = np.fft.rfft(np.bincount(pos[mk], weights=vals_lo[mk], minlength=D + 1), L)
            res[a] = np.fft.irfft(np.conj(X) * Y, L)[:D + 1]
        return res
    dd = np.arange(D + 1)
    b = np.searchsorted(DEDGES, dd, side='left') - 1
    ok = (dd > 0) & (b >= 0) & (b < len(DEDGES) - 1)
    for s_i, (lo_v, hi_v, fac) in enumerate(((w * lamv, w * lamv, None), (w * dl, w * dl, None), (w, w, S2tab), (w, w, m173tab), (w, w, S2ex), (w, w, m173ex))):
        C = cross(lo_v, hi_v)
        if fac is not None: C = C * fac[:D + 1]
        for a in range(len(BANDS) - 1):
            direct[a, :, s_i] += np.bincount(b[ok], weights=C[a][ok], minlength=len(DEDGES) - 1)
    if n in (N1, N1 + 10000):
        win_off.append((n, window(st, 1.0, 'sum', n, 1)['parts'][1]))
say(f'per-N direct: {time.time() - t0:.0f} s')
for name, si, k in (('RAW', I['RAW'], 0), ('Q (z-centred)', I['Q'], 1), ('S2N (exp 173 model, uncentred)', I['S2N'], 2),
                    ('M173 (z-centred model)', I['M173'], 3), ('S2N, exact C2', I['S2N'], 4), ('M173, exact C2', I['M173'], 5)):
    a = shape[:, :, si]; d = direct[:, :, k]
    rel = np.abs(a - d).max() / np.abs(d).max()
    say(f'{name:34s} total shape {a.sum():.10e}  per-N {d.sum():.10e}  max cell |diff| / max cell = {rel:.1e}')
rel = np.abs(shape1[:, :, I['RAW']] - shape[:, :, I['RAW']]).max() / np.abs(shape[:, :, I['RAW']]).max()
say(f'swapped reading (mode 1, near pair (p, N-q)): RAW cell by cell vs mode 0: max |diff| / max cell = {rel:.1e} '
    f'(same quadruples, same cells)')
# single-N check against exp 173's code (shifted.window off-diagonal = 2 sum_{p<q} w w 2C2F(d) at one n)
for n, off in win_off:
    r = np.zeros_like(shape)
    for g in range(2, n // 2 + 2, 2): r += T.run(g, 0, n, n + 2)
    say(f'N = {n}: shape S2N over all cells {r[:, :, I["S2N"]].sum():.10e} vs shifted.window off {off:.10e} '
        f'(rel {abs(r[:, :, I["S2N"]].sum() / off - 1):.1e})')
out.close()
