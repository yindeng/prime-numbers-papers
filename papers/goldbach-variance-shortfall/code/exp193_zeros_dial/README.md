# Experiment 193: Zeros dial for Goldbach's deficit: fake partners whose density follows the zeta zeros up to height T carry almost none of the shortfall up to T = 1000, and about a tenth at T = 3000–10⁴ where the comparison starts to be contaminated (registered "partial" by the letter, P2 fails); no flip

Run November 2, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp193_zeros_dial
python3 zeros193.py                     # zeros193.npy (3000 zeros, committed; run time not recorded)
python3 check193.py                     # check193_out.txt
