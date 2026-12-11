"""z^k coefficients of the finite-x one-swap line sum (exp 229): window variances of N_k = #{Omega(n) = k}.
Wrapper around the C binary `zkext` (moved unchanged from exp229 ext229t.c; build with `make -C lib`), and the dial file
of Selberg–Delange lambdas it reads (`dial_file`, moved from exp229 lam229.py, logic unchanged).

line_sums(L, Y, Qmax, beta=True, dials=DIALS24) -> (m, {Q: [S_1..S_4]}):
  m_k = [z^k] m_z(x) (4-term Selberg–Delange density at L = log x), S_k(Q) = sum_{2<=q<=Q} |[z^k] A_q(z)|^2 W_Y(q),
  checkpoints Q = c*Y (c = 0.25 ... 40, below Qmax) and Qmax.
V_k = 1 - mhat_k (1 + S_k / m_k^2) (mhat_k: measured or model density); exp 229 uses S(10Y) + [S(10Y) - S(5Y)].
DIALS24: exp 229's dial file (24 points on |z| = 1), copied as zk_dials24.txt."""
import os, cmath, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, 'zkext')
DIALS24 = os.path.join(HERE, 'zk_dials24.txt')


def line_sums(L, Y, Qmax, beta=True, dials=DIALS24):
    with open(dials) as f:
        out = subprocess.run([BIN, f'{L:.17g}', str(int(Y)), str(int(Qmax)), '1' if beta else '0'], stdin=f,
                             capture_output=True, text=True, check=True).stdout.strip().split('\n')
    m = [float(v) for v in out[0].split()[1:]]
    return m, {int(l.split()[0]): [float(v) for v in l.split()[1:]] for l in out[1:]}


def dial_file(NZ, rho, path, procs=4):
    """Write the dial file: NZ, then 'zr zi l0r l0i ... l3r l3i' for z_j = rho exp(2 pi i j / NZ) (exp229 lam229.py)."""
    from multiprocessing import Pool
    from .sdelange import lambdas
    zs = [rho * cmath.exp(2j * cmath.pi * j / NZ) for j in range(NZ)]
    zs = [complex(round(z.real, 15), round(z.imag, 15)) for z in zs]
    half = list(range(NZ // 2 + 1))
    with Pool(procs) as p:
        res = dict(zip(half, p.map(_one, [zs[j] for j in half])))
    with open(path, 'w') as f:
        f.write(f'{NZ}\n')
        for j, z in enumerate(zs):
            lam = res[j] if j in res else [l.conjugate() for l in res[NZ - j]]
            f.write(f'{z.real:.17g} {z.imag:.17g} ' + ' '.join(f'{l.real:.17g} {l.imag:.17g}' for l in lam) + '\n')


def _one(z):
    from .sdelange import lambdas
    return [complex(l) for l in lambdas(z)]
