"""Exp 499: validate gapcov499 against a plain numpy sieve on [A, B) (exact integer equality of every sum)."""
import sys, subprocess, os, numpy as np
A, B = int(float(sys.argv[1])), int(float(sys.argv[2]))
N = B + 20000; s = np.ones(N, bool); s[:2] = False
for i in range(2, int(N**.5) + 1):
    if s[i]: s[i*i::i] = False
p = np.nonzero(s)[0].astype(np.int64); g = np.diff(p)
idx = np.nonzero((p[:-1] >= A) & (p[:-1] < B))[0]
ref = [len(idx), int(g[idx].sum()), int((g[idx]**2).sum())] + [int((g[idx]*g[idx + j]).sum()) for j in range(1, 7)]
exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gapcov499')
out = subprocess.run([exe, str(A), str(B), '5'], capture_output=True, text=True).stdout.split('\n')
got = [sum(int(l.split()[4 + i]) for l in out if l) for i in range(9)]
print('ref', ref); print('got', got); print('exact' if ref == got else 'MISMATCH')
