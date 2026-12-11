# Experiment 717: spt(n) mod ℓ in the non-square class = level-6ℓ newspace + Eisenstein + level-6 forms of weight ℓ + 3

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp717_spt_alone/run717.sh B` takes B, a directory with `spt<ℓ>.bin` to n = 2.2·10⁷ for the 19 primes.
These come from `run715.sh` (53–73) and `run716.sh` (79–139), which take about 35 min of sptmod with four parallel
jobs. It runs `spt717.py` (25 s) and `grade717.py`. Outputs: `out717.txt`, `grade717.txt`, `time717.txt`. The level-6
pages were fetched from
`https://www.lmfdb.org/api/mf_newforms/?level=6&char_orbit_index=1&_format=json&_fields=label,dim,weight,atkin_lehner_eigenvals,traces&_max_count=100&_offset=0|100|200`.
The page at offset 300 is empty.
