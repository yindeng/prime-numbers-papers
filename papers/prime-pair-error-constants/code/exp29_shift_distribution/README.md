# Experiment 29: The distribution over the shift h of the Hardy–Littlewood pair error

Run 16 October 2026. Part of the computations behind the paper in the parent folder (see `../../README.md`).

Run every command from the paper folder (the parent of `code/`) unless a step says `cd`. Build the library first with `make -C lib` where `lib/` exists.

## Reproduction (as recorded when the computation was run)

`paircount.c N H > out.tsv` (pair counts, ~12 s for N = 10⁹, H = 10⁴); `pairblocks.c N H BLOG out.bin` (per-block counts and exact first-block Λ-weights; 13 min for N = 4·10⁹, H = 10⁵, BLOG = 22 on 2 cores, 250 MB); `blockanalyze.py out.bin N H BLOG` (assembles cumulative Λ-weighted and unweighted sums, saves `*_cum.npz`); `modelcmp.py *_cum.npz` (the table of §3 for the four classes); `analyze.py`, `fitS2.py`, `fitmodels.py` (unweighted statistics, S-dependence, Gaussianity, autocorrelation); `fourpoint_window.py h W` (the four-point window probe, 7 min). Figures: `exp29_variance_vs_lnX.png`, `exp29_histogram.png`.
