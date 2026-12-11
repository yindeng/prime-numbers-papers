# Experiment 263: whole gap distributions of consecutive primes obey the mirror (a,b) ↔ (−b,−a) and the shift by multiples of rad(q); consecutive triples obey the mirror with their two gaps swapped. All pass to 10¹², while the control comparisons fail by χ²/dof ≈ 10⁴–10⁵

Run November 12, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
cd code/exp263_mirror_identities
python3 test263.py                       # builds tri263, brute-force check, ~1 min
python3 run263.py tables263.txt 4        # 22.5 min on 4 threads; tables263.txt, 1.2 MB
python3 grade263.py tables263.txt > grade263_out.txt
```
