# Experiment 79: Perron lines for the residue-class system $p\equiv1\pmod 5$: how much of the fluctuation lies left of a given abscissa

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`sieve75.c` (bad-prime sieve → uint32 list), `lines75.py <delta> <T> <c...>` (slit tables for the four $L$-functions, zero scan `zeros75.npz`, window sums `Sw.npy`, lines `zS_<c>.npy`/`L_<c>.npy`, main terms), `analyze75.py` (fixed main terms `H_fixed.npy`, the tables above; `res75.txt`), `test75.py` (the low-height check at $\delta=0.1$, where $\Sigma w-H_{0.8}-L(0.8)$ is $10^{-4}$ of the count and the sign of $H$ was fixed). Archive `prime_count_experiment79_perron_lines_residue_class.zip` (code, the six line tables at 180 KB each, outputs; the S-integer list regenerates in 14 s).
