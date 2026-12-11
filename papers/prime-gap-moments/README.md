# Secondary terms for the moments and correlations of prime gaps from the Hardy–Littlewood conjecture

*Paper draft (3 pp.), November 30, 2026.* Author: Yindeng Jiang.

Two elementary identities turn moments and correlations of prime gaps into sums of window probabilities; with Hardy–Littlewood this gives secondary terms for every moment and lag covariance, tested to 10¹⁸.

**Status.** Draft; heuristic derivations and pre-registered numerics; not refereed.

## Contents

| Path | What |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper |
| [`source/`](source/) | LaTeX source (`paper.tex` is the main file) |
| [`code/`](code/) | Code, recorded outputs and pre-registration files of the computations the paper cites, one folder per computation |
| [`lib/`](lib/) | The parts of the author's shared library (`primelab`) that this code uses, with their tests |

## Build the PDF

```bash
make pdf      # runs pdflatex twice in source/ and copies the result to paper.pdf
```

Needs a TeX Live installation with the standard AMS packages, `geometry`, `booktabs`, `hyperref` and `xurl` (on Debian/Ubuntu: `texlive-latex-extra texlive-science texlive-fonts-recommended`).

## Reproduce the computations

Requirements: Python 3.10+ with the packages in [`../../requirements.txt`](../../requirements.txt), and for the C programs `gcc` with OpenMP.

```bash
make -C lib          # build the C programs of the library
make -C lib test     # run the library tests
```

Computations are cited in the paper as "experiment N" or "exp. N"; the code of computation N is in `code/expN_*`. Each folder has a README with the commands that were run, their running times, and which output file each command writes. Commands are run from the paper folder unless they `cd` into the computation folder. Most outputs are small and committed, so the grading and analysis scripts can be rerun without repeating the long counts.

| Computation | Topic |
|---|---|
| [`exp252_gap_tail_model`](code/exp252_gap_tail_model/) | second-order Hardy–Littlewood accounts for most of the long-gap deficit. For gaps of 1000 below 4·10¹⁸, first order overpredicts 15-fold and second order 1.5-fold; the leftover has the same sign and grows with β. Fixed-z sieve… |
| [`exp253_third_cumulant`](code/exp253_third_cumulant/) | the third Hardy–Littlewood cumulant closes most of the long-gap residual. Gaps of 1000 or more below 4·10¹⁸ are predicted to within 8% (exp 252: within a factor 1.5), with no fitted constant |
| [`exp359_third_cumulant`](code/exp359_third_cumulant/) | The third cumulant of prime counts in short windows: Hardy–Littlewood's triples, seen directly |
| [`exp497_gap_moment`](code/exp497_gap_moment/) | The constant in the second moment of prime gaps: a closed form, −2 − ln 2π |
| [`exp499_gap_covariance`](code/exp499_gap_covariance/) | The harmonic law of gap covariances from forward distances: κ_j → ½ for every lag, and why exp 36 saw 0.466 |
| [`exp503_gap_literature`](code/exp503_gap_literature/) | Literature check: the second-moment constant and the harmonic law for prime gaps |
| [`exp504_gap_moments`](code/exp504_gap_moments/) | Secondary terms for all moments of prime gaps |

The paper quotes one earlier measurement (a cumulative constant below 10¹²) whose code is not part of this repository.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026primegapmoments,
  author = {Jiang, Yindeng},
  title  = {Secondary terms for the moments and correlations of prime gaps from the Hardy–Littlewood conjecture},
  note   = {Paper draft, November 30, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/prime-gap-moments. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
