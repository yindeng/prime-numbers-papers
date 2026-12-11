"""sptmod (moved from exp 703 spt703.c): spt(n) and p(n) mod l, one byte per n."""
import os, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'sptmod')


def build():
    if not os.path.exists(BIN):
        subprocess.run(['make', '-C', os.path.join(HERE, '..'), 'primelab/sptmod'], check=True)


def direct(n):   # spt(n) and p(n) by enumerating partitions as non-increasing tuples
    spt = p = 0
    def rec(rem, mx, parts):
        nonlocal spt, p
        if rem == 0:
            p += 1; spt += parts.count(parts[-1]); return
        for k in range(min(rem, mx), 0, -1): rec(rem - k, k, parts + [k])
    rec(n, n, []); return spt, p


def test_against_direct_count():
    build()
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([BIN, '40', d], check=True)            # default l = 5, 7, 11, 13
        subprocess.run([BIN, '40', d, '17,29,31'], check=True)
        for l in (5, 7, 11, 13, 17, 29, 31):
            S = open(f'{d}/spt{l}.bin', 'rb').read(); P = open(f'{d}/p{l}.bin', 'rb').read()
            assert len(S) == 41
            for n in range(1, 41):
                spt, p = direct(n)
                assert S[n] == spt % l and P[n] == p % l, (l, n)


def test_rejects_unsupported_primes():
    build()
    with tempfile.TemporaryDirectory() as d:
        for bad in ('2', '257', '5,9,258'):
            assert subprocess.run([BIN, '10', d, bad], capture_output=True).returncode == 2
