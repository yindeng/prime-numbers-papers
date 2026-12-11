# Experiment 714: 12·spt(n) + (24n − 1)·p(n) mod ℓ is a Hecke eigenform in the non-square class for ℓ = 11, 17, 19, 29, 31, 37

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp714_spt_hecke/run714.sh DIR` runs four steps: `sptmod 22000000` for 11, 17, 19, 23, 29 and for
31, 37, 41, 43, 47 (two parallel jobs, 1,893 s and 1,897 s), then `hecke714.py` (fresh range and ℓ = 11, a few minutes),
then `grade714.py`. The bins (22 MB per prime and function) are not committed. `posthoc714.py DIR` writes `posthoc714.txt`
(2 min). Outputs: `out714_fresh.txt`, `out714_l11.txt`, `grade714.txt`, `time714.txt`.
