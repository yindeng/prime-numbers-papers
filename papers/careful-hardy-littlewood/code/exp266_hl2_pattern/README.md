# Experiment 266: an admissible pattern that breaks the second Hardy–Littlewood conjecture. 1622 admissible slots fit in 13 700 consecutive integers, more than the 1620 primes up to 13 700; known in principle (Hensley–Richards 1974) and beaten in size by Engelsma's 447 slots in 3159

Run November 12, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

From `code/exp266_hl2_pattern/`, with python3 and numpy:
- `python3 scan266.py 400000 <y ...>`: about 1–5 min per y.
- `python3 anneal266.py 3159 <seed> 3000000 <T>`: about 4 min.
- `PYTHONPATH=../../lib python3 final266.py`: about 4 min; writes the two tuples and `final266_out.txt`.
