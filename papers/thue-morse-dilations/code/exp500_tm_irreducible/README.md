# Experiment 500: the Thue–Morse dilation polynomials are irreducible, so the dominant root always occurs. For a = 2^k + 1 this completes the argument that k × rate → log₂ 3

Run November 30, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp500_tm_irreducible
python3 irr500.py 2 1000 > irr500_out.txt    # 2.7 min (python-flint 0.9.0)
```
