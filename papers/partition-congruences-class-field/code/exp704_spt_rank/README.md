# Experiment 704: the class-field rule for spt(n) holds for every ℓ up to 23 and for every class-group shape

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

In `code/exp704_spt_rank/`, with lib at the recorded commit (lib sources identical to e54271fa). Timings are in
`time704.txt`.

- `make -C ../../lib primelab/sptmod; ../../lib/primelab/sptmod 12000000 B 5,7,11,13,17,19,23,29,31` (18 min on
  4 cores, run alongside pc701; 9 files of 12 MB each per kind in B, not committed).
- D = `./pc701 8000000 12000000 dump`, built from exp 701's folder (`gcc -O3 -march=native -fopenmp`), 80 min on 4
  cores. 3.6 M lines, not committed.
- `python3 cls704.py D B 8000000 12000000 5,7,11,13,17,19,23,29,31 > out704.txt` (7.5 min, 4 workers). It was run twice. The first run printed "(lib/ modified)" only because the built `sptmod` binary was untracked. After `lib/primelab/.gitignore` was added, the rerun gave identical counts;
  `python3 grade704.py out704.txt > grade704.txt`.
- Calibration: the same with exp 701's `pc701 6000000 8000000 dump` and `sptmod 8000000`, range 6000000 8000000.
