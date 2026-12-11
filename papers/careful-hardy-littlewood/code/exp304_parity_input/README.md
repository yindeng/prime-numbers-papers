# Experiment 304: what parity input gives primes in one sequence. Parity randomness inside divisibility classes (Hooley's Möbius condition) is known NOT to suffice when the two levels of distribution add up to less than 1 (Ford), and is open beyond that. The proven route needs a bilinear estimate (Friedlander–Iwaniec). With divisibility known up to nearly the full size (Bombieri), the prime count hinges on one number, which is fixed by whether parity on the "rough" members matches the random model. The pattern / single-sequence asymmetry is real but is linear vs non-linear: a degree-2 sequence has divisibility statistics only up to the square root of its size

Run November 15, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`python3 code/exp304_parity_input/identity304.py > identity304_out.txt` (seconds). Sources: Ford, arXiv math/0401215 (Trans. AMS 357 (2005) 1663–1674); Friedlander–Iwaniec, *Asymptotic sieve for primes*, Annals 148 (1998), arXiv math/9811186; Tao, "Notes on the Bombieri asymptotic sieve", terrytao.wordpress.com, 2016-07-17.
