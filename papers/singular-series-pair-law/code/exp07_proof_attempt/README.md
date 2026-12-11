# Experiment 7: literature review and proof attempt for the variance law of prime patterns

Run October 10, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

Scripts, in order: `ssumf.c` (sieve for $s_D$ and the models), `an.py` (prefix sums to $F_D$, model sums, $R_D$), `cusp.py` (residue polynomials $Q_{h_0}$), `analysis.py`, `make_tables.py`. Side checks: `ssum3.c` with `an3.py` (smoother weights), `t3.py` (closed form for $K$), `t4.py` (Theorem 3 against direct sums), and `review/` (the referee's independent scripts). Requires `gcc`, `numpy`, `mpmath`, `sympy`, `matplotlib`. The 30 sieve runs at $2^{30}$ take one to three minutes each on one core.

Checks performed:

- **Two independent derivations of the coefficients** agree to the four decimals compared: the series code here and a separate calculation made during the literature search.
- **A separate referee** re-derived Proposition 1, Corollary 2, Theorem 3 and the formula for $K$ without seeing the code, and checked them with its own sieve to $2\times10^6$. It found one gap in a proof (a division by a factor that vanishes at $p=2,3$ for twins) and overclaims or misstatements in sections 2, 3.1, 4.2 and 4.3. All are corrected above.
- **Two code paths agree.** `an.py` and `an3.py` give the same $R_D$ for twins to $2^{24}$.
- **The $k=1$ case** reproduces $\gamma+\ln2\pi-1$.
- **A precision bug was caught and fixed.** The first version of the sieve accumulated $\ln\big((p-g_p)/(p-1)\big)$ directly, which loses all precision for $p>3\times10^9$ and shifted the model sums by 0.01 at $2^{30}$. It showed up as a disagreement between $R_D$ and $F_D-Q_D$. `ssumf.c` uses `log1p`; the four affected runs were redone. `ssum.c` is kept only because the $s_D$ sums for twins and pairs at distance 6 came from it, and that mode is unaffected.

Not checked: the estimates sketched in sections 4.2 and 4.3; the exact form of Aryan's bounds, which I have only through the search summaries.
