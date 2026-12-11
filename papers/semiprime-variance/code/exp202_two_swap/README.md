# Experiment 202: The two-swap term of H15 — the recipe's r-swap terms are the z-measure's r-coordinate terms (exact for k ≤ 5), and the one-swap curve above θ = ½ is the first Bonferroni term

Run November 3, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
make -C lib primelab/zmeas
cd code/exp202_two_swap
python3 sym202.py 4 > sym202_out.txt            # 50 s (residues by truncated series; sympy.residue took 3 min at k = 3 and did not finish k = 4 in an hour)
python3 sym202.py 6 > sym202_k6_out.txt         # extension after registration: k = 5 passes (90 min); k = 6 not completed (stopped at 2 h)
./run202.sh "40 60 80 100" "0.5 0.75 1.25 1.5 2 3"   # lam202/; n = 100: ~3 min per dial, in parallel
python3 ana202.py "40 60 80 100"                # ana202_out.txt, ana202.json
python3 grade202.py                             # grade202_out.txt
```
Registered the recorded commit (`pred202.txt`); `lib/` changed in this experiment (`zmeas.c` option, test, README changelog), committed before the registered runs.
