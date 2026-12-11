# Experiment 311: the parity-principle tests on Ramanujan's τ, side by side with λ. The modular form passes the conditional and coupling tests like λ, but its one- and two-point sums are far smaller than random: partial sums grow like x^{0.26} (λ: x^{0.50}) and neighbour sums Σa(n)a(n+h) hardly grow at all (exponent 0.09; λ: 0.56). The SU(2) analogue is rigid, not pseudorandom; conditioning on Ω(n) makes it look random again

Run November 16, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp311_modular_form/`:
- **τ:** `gcc -O3 -march=native -o tau311 tau311.c -lm; ./tau311` (2 min; writes `a311.bin`, 67 MB, not committed).
- **Statistics:** `python3 stats311.py > stats311_out.txt` (seconds; first line `provenance_line()`).
- **Post hoc:** `python3 posthoc311.py > posthoc311_out.txt`.
