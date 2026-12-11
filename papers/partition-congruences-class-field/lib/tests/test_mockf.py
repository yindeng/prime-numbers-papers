"""mockf (moved from exp 705 mt705.c): coefficients of Ramanujan's mock theta f(q) mod l."""
import os, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, '..', 'primelab', 'mockf')


def build():
    if not os.path.exists(BIN):
        subprocess.run(['make', '-C', os.path.join(HERE, '..'), 'primelab/mockf'], check=True)


def direct(N):   # f(q) = sum_{n>=0} q^{n^2} / (-q;q)_n^2, as exact integer series to q^N
    tot = [0] * (N + 1); tot[0] = 1; n = 1
    while n * n <= N:
        den = [1] + [0] * N                        # (-q;q)_n^2 = prod_{k<=n} (1+q^k)^2
        for k in range(1, n + 1):
            for _ in range(2):
                for i in range(N, k - 1, -1): den[i] += den[i - k]
        inv = [0] * (N + 1); inv[0] = 1               # 1/den
        for i in range(1, N + 1): inv[i] = -sum(den[j] * inv[i - j] for j in range(1, i + 1))
        for i in range(N + 1 - n * n): tot[i + n * n] += inv[i]
        n += 1
    return tot


def test_against_definition():
    build(); N = 60; f = direct(N)
    assert f[:8] == [1, 1, -2, 3, -3, 3, -5, 7]          # OEIS A000025
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([BIN, str(N), d, '5,11,13,73,251'], check=True)
        for l in (5, 11, 13, 73, 251):
            a = open(f'{d}/a{l}.bin', 'rb').read()
            assert len(a) == N + 1 and all(a[n] == f[n] % l for n in range(N + 1)), l


def test_rejects_unsupported_primes():
    build()
    with tempfile.TemporaryDirectory() as d:
        assert subprocess.run([BIN, '10', d, '257'], capture_output=True).returncode == 2
