# Experiment 212: exp 207's 4-point correction $B$ in exp 197's exact per-N centring. Same law as exp 211 with no centring depth ($B\cdot\mathrm{diag}/2N^2=\tfrac38\ln2\cdot\ln N-0.339$; diagonal profile identically zero), so $B$ is past its peak and falls slowly. In $p\ge0.3N$ it nearly matches the measured shortfall (0.0184 vs 0.0135 at $10^6$), but below $0.3N$ it exceeds it several-fold (0.031 vs 0.001 at $10^6$, 0.027 vs 0.009 at $10^7$)

Run November 4, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp212_b_cent197
python3 local212.py                       # pole orders, means
python3 closed212.py                      # closed forms -> closed212_forms.py (~10 min)
python3 shape212.py 1e4 2e4; python3 shape212.py 4e4 8e4; python3 phi212.py 1e4 2e4; python3 phi212.py 4e4 8e4
python3 theory212.py
