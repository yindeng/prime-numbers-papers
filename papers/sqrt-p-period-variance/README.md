# The fluctuations of the continued-fraction period of √p

*Numerical account (5 pp.), December 10, 2026.* Author: Yindeng Jiang.

The variance of log ε_p − λℓ(p) is a mixture controlled by the number of cycles of the reduction map, with two levels set by the norm of the fundamental unit, and an exact palindrome doubling.

**Status.** Numerical account; the half-sum identity is a proof draft.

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
| [`exp639_cf_periods_sqrt_p`](code/exp639_cf_periods_sqrt_p/) | continued-fraction periods of √p against Lévy, Gauss–Kuzmin and the Lévy CLT |
| [`exp683_cf_coverage`](code/exp683_cf_coverage/) | why the period of √p fluctuates with variance σ²ℓ: a mixture by coverage of the reduced forms |
| [`exp752_cf_variance`](code/exp752_cf_variance/) | the √p period variance is set by the cycle count, not smoothly by coverage |
| [`exp753_unit_norm`](code/exp753_unit_norm/) | the √p period-variance alternation is the fundamental unit's norm |
| [`exp754_variance_derivation`](code/exp754_variance_derivation/) | the √p variance levels come from an exact palindrome doubling times the half-period fluctuation |
| [`exp755_halfsum_identity`](code/exp755_halfsum_identity/) | the √p half-sum identity SL − SR = −ln 2 is the central norm (proof draft) |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026sqrtpperiodvariance,
  author = {Jiang, Yindeng},
  title  = {The fluctuations of the continued-fraction period of √p},
  note   = {Numerical account, December 10, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/sqrt-p-period-variance. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
