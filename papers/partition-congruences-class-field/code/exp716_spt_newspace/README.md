# Experiment 716: spt mod ℓ carries the Hecke module of the level-6ℓ newspace with Atkin–Lehner signs (−, −, −)

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`code/exp716_spt_newspace/run716.sh DIR` runs four `sptmod 22000000` jobs: 79, 83, 89; 97, 101, 103; 107, 109, 113;
and 127, 131, 137, 139 (2,058–2,059 s each). Then it runs `module716.py` (22 s), `newspace716.py` on `lmfdb/` and
`grade716.py`. The first run graded only ℓ = 79 and 83, because the other LMFDB files had not arrived. The last two steps
were rerun once all files were in `lmfdb/`; `out716_module.txt` was not recomputed. The exploration outputs come from
`module716.py` on exp 715's bins and `newspace716.py` on the same `lmfdb/` files. The LMFDB files come from
`https://www.lmfdb.org/api/mf_newforms/?level=6ℓ&weight=2&char_orbit_index=1&_format=json&_fields=label,dim,atkin_lehner_eigenvals,traces&_max_count=100`.
Outputs: `out716_module.txt`, `out716_lmfdb.txt`, `grade716.txt`, `time716.txt`.
