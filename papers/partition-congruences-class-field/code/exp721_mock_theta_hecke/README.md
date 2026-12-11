# Experiment 721: Ramanujan's mock theta f(q) mod ℓ is a Hecke module of weight-2 forms of level 3ℓ and 6ℓ

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```
make -C lib primelab/mockf
cd code/exp721_mock_theta_hecke
./run721.sh /path/to/bindir            # about 10 minutes; writes a<l>.bin (20 MB each, not committed), out721.txt
python3 grade721.py out721.txt > grade721.txt
