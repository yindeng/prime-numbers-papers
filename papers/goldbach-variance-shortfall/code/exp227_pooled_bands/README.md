# Experiment 227: the shortfall account pooled over eighteen 10% bands. The long-range cancellation is detected ($D_{173}-B=-0.0098\pm0.0040$ over 18 bands, 14/18 negative, against $-0.0108$ predicted) and the genuinely 4-point remainder is zero ($+0.0044\pm0.0040$); but the closed form gives the far term's mean, not its band value: it sits 0.004 above the data at $5\cdot10^5$–$2\cdot10^6$ and misses by $\pm0.02$–$0.03$ at independent windows above $10^7$ (exp 225's registered $10^7$ forecast fails), while UP's short window is forecast to 0.002 up to $4\cdot10^7$ and not beyond (second registration: P6 passes, P7 fails)

Run November 7, 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

```bash
cd code/exp227_pooled_bands
./chain_counts.sh; ./chain_counts2.sh   # (the second chain is optional)      # 12 full counts, 3 workers: 237–6937 s per band on a shared 4-core machine (two chains, lock files; 6.4 h wall in all) (run227.log)
./chain_terms.sh       # 12 x 2-point terms (S = 10) + 6e6 (S = 5), one core: 207–733 s per band, 6e6 1682 s (terms227.log)
python3 far227_1e7.py 5   # exp 225's P1 at 1e7, one core: 3507 s under load; farhigh227.py 1.5e7 2e7 3e7: 774, 1499, 1467 s; check227_1e7.py ~30 min
python3 farhigh227.py 1.5e7 2e7 3e7; python3 check227_1e7.py; python3 wick227.py 5.5e5 1e6 2e6 4e6 6e6 1.05e7
python3 lagid227.py 1.5e6 6.3e6 1.05e7 2.02e7 3.03e7   # 2-40 s each (3e7: 3 GB)
python3 lagper227.py 2.02e7 17 12                          # ~3 min
for s in corr227 first227 nearid227; do python3 $s.py 1.05e6 1.5e6 2.1e6 3.05e6 4.2e6 6.3e6 1.05e7 1.515e7 2.02e7; done   # ~1 min each
python3 corr227.py 1200000 1320000 ... 25000000   # the 32 fresh N of pred227d.txt (list there); ~10 min
python3 derive227.py; python3 zeros227.py              # seconds
python3 lchi227.py 400                                  # zeros of L(s, chi_-3), ~4 min
python3 farhigh227.py 4e7 5e7                              # 12.6 GB each: run alone (6e7 is killed at 14 GB)
python3 farlite227.py 4e7 --check; python3 farlite227.py 6e7; python3 farlite227.py 1e8   # window FFTs, 4-8 GB; 26, 36, 70 min
./chain_c.sh            # third registration: counts at 2.2e6, 2.42e6, 2.662e6 (3 workers, 64-93 min each) and their terms (25 min each)
python3 pool227.py     # pooling and grading, ~1 min (reads exps 220, 222, 223, 226 counts and exp 223 terms)
```
All files written are under 0.3 MB each and committed (the checkpoints are removed at the end of each count).
