import os, subprocess
import sympy

HERE = os.path.dirname(__file__)
BIN = os.path.join(HERE, '..', 'primelab', 'omegajoint')


def omega(n):
    return sum(sympy.factorint(n).values())


def test_brute_force_small_window():
    x0, B, NS, H = 100000, 4000, 2, [1, 2, 7]
    out = subprocess.run([BIN, str(x0), str(B), str(NS), ','.join(map(str, H))],
                         capture_output=True, text=True, check=True).stdout
    M, J = {}, {}
    for l in out.splitlines():
        t = l.split()
        if t[0] == 'M': M[(int(t[1]), int(t[2]))] = int(t[3])
        elif t[0] == 'H': J[tuple(map(int, t[1:5]))] = int(t[5])
    O = {n: omega(n) for n in range(x0, x0 + B + max(H))}
    sub = B // NS
    wantM, wantJ = {}, {}
    for s in range(NS):
        for n in range(x0 + s * sub, x0 + (s + 1) * sub):
            wantM[(s, O[n])] = wantM.get((s, O[n]), 0) + 1
            for h in H:
                k = (h, s, O[n], O[n + h]); wantJ[k] = wantJ.get(k, 0) + 1
    assert M == wantM and J == wantJ


def test_large_start_matches_sympy():
    x0 = 10 ** 14
    out = subprocess.run([BIN, str(x0), '200', '1', '3'], capture_output=True, text=True, check=True).stdout
    M = {int(l.split()[2]): int(l.split()[3]) for l in out.splitlines() if l.startswith('M ')}
    want = {}
    for n in range(x0, x0 + 200):
        a = omega(n); want[a] = want.get(a, 0) + 1
    assert M == want
