"""Finite-x one-swap line sum for z^Omega window variances (exp 133): Python wrapper around the C binary `oneswap`
(moved unchanged from exp133 q133.c; build with `make -C lib`).

line_sum(z, lam, L, Y, Qmax, beta) returns {Q: S(Q)} for the checkpoints Q = c*Y (c = 0.25 ... 40, below Qmax) and Qmax,
  S(Q) = sum_{2<=q<=Q} |a_q|^2 W_Y(q),  lam = 4 Selberg–Delange coefficients (primelab.sdelange.lambdas), L = log x.
beta=True adds the first-order coprimality factor 1 + (z-1) beta_q / log(x/P) (exp 133's post hoc variant).
V = 1 - (|m|^2/D) (1 + S) gives the window variance; exp 133 uses S(20Y) plus the tail estimate S(20Y) - S(10Y).
This wrapper is new (exp137); exp 133's run133.line_sum fixed Qmax = 40 Y."""
import os, subprocess

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'oneswap')


def line_sum(z, lam, L, Y, Qmax, beta=False):
    z = complex(z)
    args = [BIN, f'{L:.17g}', str(Y), str(Qmax), f'{z.real:.17g}', f'{z.imag:.17g}']
    args += [f'{v:.17g}' for l in lam for v in (complex(l).real, complex(l).imag)]
    env = dict(os.environ, Q133_BETA='1' if beta else '0')
    out = subprocess.run(args, capture_output=True, text=True, check=True, env=env).stdout
    return {int(a): float(b) for a, b in (l.split() for l in out.strip().split('\n'))}
