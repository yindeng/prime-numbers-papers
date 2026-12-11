# Experiment 715: the spt Hecke eigenvalues mod ℓ are those of an elliptic curve of conductor 6ℓ

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp715_spt_curves/run715.sh DIR` needs DIR/b with exp 714's bins (`run714.sh`). It adds `sptmod 22000000`
for 53, 59, 61 and 67, 71, 73 (913 s and 932 s), then runs `hecke715.py` (seconds) and `grade715.py`. Outputs:
`out715_P1.txt`, `out715_new.txt`, `grade715.txt`, `time715.txt`.
