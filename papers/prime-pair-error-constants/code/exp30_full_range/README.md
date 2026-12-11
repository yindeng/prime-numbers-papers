# Experiment 30: The pair error over the full shift range 0 < h < X, and the mean square E(N)

Run 16 October 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`fullrange.py k` sieves Λ on [1, 2ᵏ], computes r(h) for all h by `numpy.fft.rfft` (14 s for k = 26, peak ≈ 3.5 GB), checks four values directly, builds 𝔖(h) for all even h by sieving on odd primes, and saves `full_k.npz`. `profile.py full_k.npz` prints the h/X profile under three normalizations; `model_full.py k …` the model comparison above.
