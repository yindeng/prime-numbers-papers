"""Exp 721 exploration (before pred721.txt): f721.py with words avoiding l, for l = 11-73 on scratch bins N = 2*10^6.
usage: python3 f721.py BINDIR LMDIR l1,l2,...   BINDIR/a<l>.bin from lib mockf; LMDIR/n<L>.json LMFDB records."""
import sys, os, json, itertools
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'lib'))
import primelab
from primelab import spthecke as M, level6k as LK

QS = [5, 7, 11, 13, 17, 19]


def T(v, q, l):
    """weight-1/2 Hecke operator on v indexed by n (N = 24n - 1), mod l."""
    top = len(v) - 1; nmax = ((24 * top - 1) // (q * q) + 1) // 24
    n = np.arange(nmax + 1); N = 24 * n - 1; N[0] = 1
    out = np.zeros(nmax + 1, np.int64); n2 = (q * q * N + 1) // 24
    out[:] = v[n2]
    qi = pow(q, -1, l)
    out = (out + M.chi12(q) * M.legv(N, q) * qi * v[:nmax + 1]) % l
    h = N % (q * q) == 0; out[h] = (out[h] + qi * v[((N[h] // (q * q)) + 1) // 24]) % l
    out[0] = 0; return out


def word(v, w, l):
    for q in w: v = T(v, q, l)
    return v


def rank(rows, l):
    m = min(len(r) for r in rows)
    return len(M.rref_rows(np.array([r[1:m] for r in rows]), l)[0])


def chim3(q): return 1 if q % 3 == 1 else -1


def pieces(l, lmdir):
    out = []
    for L, sig in [(3 * l, (-1, 1)), (6 * l, (1, -1, 1))]:
        for f in json.load(open(f'{lmdir}/n{L}.json'))['data']:
            if tuple(s for p, s in f['atkin_lehner_eigenvals']) == sig: out.append(f)
    return out


def polmul(A, B, l):
    C = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        for j, b in enumerate(B): C[i + j] = (C[i + j] + a * b) % l
    return C


def main():
    bindir, lmdir, ls = sys.argv[1], sys.argv[2], [int(x) for x in sys.argv[3].split(',')]
    print(primelab.provenance_line())
    words = sorted({tuple(sorted(c)) for k in range(0, 6) for c in itertools.combinations_with_replacement([5, 7, 11, 13], k)
                    if np.prod(c, dtype=np.int64) <= 400}, key=lambda c: (int(np.prod(c, dtype=np.int64)), c))
    for l in ls:
        words_l = [x for x in words if l not in x]
        a = np.fromfile(f'{bindir}/a{l}.bin', np.uint8).astype(np.int64); n = np.arange(len(a))
        w = np.where(M.legv(1 - 24 * n, l) == -1, a, 0); w[0] = 0
        B, vecs, last = [], [], 0
        for i, wd in enumerate(words_l):
            v = word(w, wd, l)
            if rank(vecs + [v], l) > len(vecs): B.append(wd); vecs.append(v); last = i
        stable = len(words_l) - 1 - last
        P = pieces(l, lmdir); D = sum(int(f['dim']) for f in P)
        print(f'l {l} rank {len(B)} D {D} words_after_last_increase {stable} basis {B} pieces {[f["label"] for f in P]}', flush=True)
        r = len(B)
        for q in QS:
            if q == l: continue
            TB = [T(v, q, l) for v in vecs]; mm = min(len(v) for v in TB)
            X = np.array([v[1:mm] for v in vecs]); Y = np.array([v[1:mm] for v in TB])
            if mm - 1 < r + 10: print(f'  q {q} cols {mm - 1} undetermined'); continue
            ri, _ = M.rref_rows(X.T.copy(), l); Mq = M.solve_mod(X.T[ri], Y.T[ri], l)
            consistent = bool(np.all((Mq.T @ X - Y) % l == 0)) if Mq is not None else False
            # Mq solves X.T[ri] @ Mq = Y.T[ri]: Y = Mq.T @ X on all columns when consistent
            cp = [int(c) % l for c in M.charpoly(Mq, l)]; tr = int(np.trace(Mq)) % l
            s = chim3(q) * pow(q, -1, l) % l
            ptr = s * sum(int(f['traces'][q - 1]) for f in P) % l
            pc = [1]; na = False
            for f in P:
                c = LK.cp_weight(f, q, l, 2)
                if c is None: na = True; break
                pc = polmul(pc, LK.scale_roots(c, s, l), l)
            cpres = 'n/a' if na else ('EQUAL' if pc == cp else 'DIFF')
            print(f'  q {q} cols {mm - 1} consistent {consistent} trace {tr} predicted {ptr} {"OK" if tr == ptr else "BAD"} charpoly {cpres}', flush=True)


if __name__ == '__main__':
    main()
