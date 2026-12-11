import os, random, subprocess
import sympy

BIN = os.path.join(os.path.dirname(__file__), '..', 'primelab', 'omegapoll')


def test_against_sympy():
    rng = random.Random(5)
    vals = [2, 3, 4, 1 << 62, 999999999989, 10 ** 18 + 9, 2 ** 61 - 1, 1000000007 * 998244353]
    vals += [rng.randrange(2, 9 * 10 ** 18) for _ in range(60)] + [rng.randrange(2, 3 * 10 ** 9) ** 2 for _ in range(10)]  # squares below 2^63 (the documented range)
    out = subprocess.run([BIN], input='\n'.join(map(str, vals)), capture_output=True, text=True, check=True).stdout.split('\n')
    for v, line in zip(vals, out):
        om, pr = map(int, line.split())
        assert om == sum(sympy.factorint(v).values()), v
        assert pr == int(sympy.isprime(v)), v
