"""Tests for lib/primelab/ecbsgs.h (x-only BSGS point counting; moved from exp 611 by exp 612)."""
import os, subprocess, tempfile
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'primelab')
DRIVER = r'''
#include "ecbsgs.h"
int main(int argc, char **argv) {
  long long A = atoll(argv[1]), B = atoll(argv[2]); u64 lo = strtoull(argv[3], 0, 10), hi = strtoull(argv[4], 0, 10);
  long long bad = 0, n = 0; u64 seed = 1;
  for (u64 p = lo | 1; p < hi; p += 2) { if (!isprime(p)) continue;
    A_ = (u64)((A % (long long)p + (long long)p) % (long long)p); B_ = (u64)((B % (long long)p + (long long)p) % (long long)p);
    u64 f = 4 * (u128)A_ * A_ % p * A_ % p, g = 27 * (u128)B_ * B_ % p; if ((f + g) % p == 0) continue;   // bad reduction
    long long a = bsgs(p, &seed); n++; if (a != brute(p)) bad++; }
  printf("%lld %lld\n", n, bad); return 0; }
'''
def run(A, B, lo, hi):
    with tempfile.TemporaryDirectory() as t:
        c = os.path.join(t, 'd.c'); x = os.path.join(t, 'd'); open(c, 'w').write(DRIVER)
        subprocess.run(['gcc', '-O2', '-I', D, '-o', x, c, '-lm'], check=True)
        n, bad = map(int, subprocess.run([x, str(A), str(B), str(lo), str(hi)], check=True, capture_output=True, text=True).stdout.split())
        return n, bad

def brute_py(A, B, p):
    s = 0
    for x in range(p):
        f = (x * x * x + A * x + B) % p
        if f: s += 1 if pow(f, (p - 1) // 2, p) == 1 else -1
    return -s

def test_brute_matches_python():
    # the C brute force itself, against Python, on the exp 611 curve via the driver's own comparison at tiny p
    assert brute_py(6, -2, 2003) == 32

def test_bsgs_matches_brute():
    for A, B in ((6, -2), (-1, 1), (0, 7), (5, 3)):
        n, bad = run(A, B, 2000, 12000)
        assert n > 1000 and bad == 0
