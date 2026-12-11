# Experiment 197: Goldbach's shortfall survives exact per-N centring over Z: with each count centred on its exact Hardy–Littlewood mean given which primes divide N, and the model built the same way, the Goldbach–pairs gap is 0.021 ± 0.005 against 0.023 uncentred (registered "survives"; P1, P3 pass)

Run November 3, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp197_exact_centring
python3 check197.py                     # check197_out.txt (~8 min)
python3 run197.py ex 1000000 2000000 500 1970 ; python3 grade197.py ex      # exploration (logs committed)
