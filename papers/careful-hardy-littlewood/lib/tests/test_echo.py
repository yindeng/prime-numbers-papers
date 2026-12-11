import os, subprocess

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, '..', 'primelab', 'echo')
EXP302 = os.path.join(HERE, '..', '..', 'code', 'exp302_pretentious', 'predict302.txt')


def block(path, header_pred):
    out, on = [], False
    for l in open(path):
        if l.startswith('# echo302'):
            on = header_pred(l)
            continue
        if on and l.startswith('P '):
            out.append(l.strip())
    return out


def test_reproduces_exp302_n32_window():
    got = subprocess.run([BIN, 'predict', '2', '10000000', '20000000'], capture_output=True, text=True, check=True).stdout
    got = [l.strip() for l in got.splitlines() if l.startswith('P ')]
    want = block(EXP302, lambda l: 'f=2 X1=10000000 X2=20000000' in l)
    assert got == want and len(got) == 8


def test_measure_small_window():
    import sympy
    out = subprocess.run([BIN, 'measure', '3', '1000', '3000'], capture_output=True, text=True, check=True).stdout
    S = {int(l.split()[1]): int(l.split()[3]) for l in out.splitlines() if l.startswith('S ')}
    want = {}
    for n in range(1000, 3000):
        a = sum(sympy.factorint(n).values())
        if a < 9: want[a] = want.get(a, 0) + (-1) ** sum(sympy.factorint(n * n + 1).values())
    assert all(S.get(a, 0) == want.get(a, 0) for a in range(1, 9))
