# Experiment 308: the density dial. Flipping the sign on a set of primes of density θ gives a mean ≈ H·(log x)^{−2θ}/Γ(1 − 2θ), confirmed across θ with the predicted sign flip. At θ = ½ there is a second parity-type zero (1/Γ(0) = 0): a character-type half (p ≡ 3 mod 4) cancels to logarithmic size, two structureless halves ({p√2}, {p√3} < ½) cancel at square-root rate like λ, and the self-referential half {p : λ(p+1) = +1} also cancels at square-root rate, with a constant about 5 times larger

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp308_density_dial/`, with `OMP_WAIT_POLICY=passive`:
- **Constants (no λ):** `gcc -O3 -march=native -o hconst308 hconst308.c -lm; ./hconst308 1000000000 > hconst308_out.txt` (30 s), then `python3 theory308.py`.
- **Build:** `gcc -O3 -march=native -fopenmp -o half308 half308.c -lm`.
- **Runs:** `./half308 10000000000 1 > half308_1e10_self.txt` (5 min, about 1.3 GB for the λ bitset) and `./half308 100000000000 0 > half308_1e11.txt` (26 min), each with a provenance first line.
- **Grading:** `python3 grade308.py > grade308_out.txt`.
