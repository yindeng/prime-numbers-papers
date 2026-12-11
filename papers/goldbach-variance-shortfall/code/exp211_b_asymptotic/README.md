# Experiment 211: how exp 207's 4-point correction $B$ depends on $N$, on paper. It is a Montgomery–Soundararajan-type secondary term: $B\cdot\mathrm{diag}/2N^2 = (\tfrac38\ln2+\alpha_\Phi(z))\ln N+\beta(z)$, with $\alpha_\Phi$ small and vanishing as $z\to\infty$, so $B\to0$ like $(\ln2+\tfrac83\alpha_\Phi(z))/\ln N$ after a peak at $N^*(z)$ that moves out fast with the centring depth; this explains exp 210's crossing

Run November 4, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp211_b_asymptotic
