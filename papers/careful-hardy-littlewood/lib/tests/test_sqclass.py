import os, subprocess
import sympy

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, '..', 'primelab', 'sqclass')
EXP295 = os.path.join(HERE, '..', '..', 'code', 'exp295_parity_split', 'sqclass295_dev_1e9.txt')


def run(*args):
    return subprocess.run([BIN, *map(str, args)], capture_output=True, text=True, check=True).stdout.splitlines()


def test_h1_reproduces_exp295():
    got = [l for l in run(10 ** 9, 40, 100) if not l.startswith('#')]
    want = [l.strip() for l in open(EXP295) if l.startswith('T ')]
    assert got == want


def test_small_shifts_against_brute_force():
    X = 200000
    for h in (1, 2, -1, -2, 3, 6):
        last = [l for l in run(X, 40, 30, h) if l.startswith('T ')][-1].split()
        cut = int(last[1])
        T = 0
        for p in sympy.primerange(2, cut + 1):
            v = p + h
            if v <= 0:
                continue
            core = sympy.factorint(v); s = 1
            for q, e in core.items():
                if e % 2: s *= q
            if s <= 30:
                T += (-1) ** len([q for q, e in core.items() if e % 2])
        assert T == int(last[2]), (h, T, last)
