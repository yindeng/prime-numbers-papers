# Smooth values of polynomials and shifted primes at finite size: Dickman's law with exact local densities

*Paper draft (5 pp.), December 7, 2026.* Author: Yindeng Jiang.

A no-fit Dickman-type model with exact local valuation laws for smooth values of polynomials and of p ∓ 1, tested against counts where Dickman's ρ is off by factors of 3 to 21.

**Status.** Draft; numerical and heuristic.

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
| [`exp658_largest_factor`](code/exp658_largest_factor/) | the largest prime factor of n²+1 |
| [`exp659_cofactor_constant`](code/exp659_cofactor_constant/) | closed form for the n²+1 cofactor constant K |
| [`exp685_quadratic_largest_factor`](code/exp685_quadratic_largest_factor/) | the largest-factor constant K for n²+1 and n²+n+1, with a literature check |
| [`exp743_smooth_quadratic`](code/exp743_smooth_quadratic/) | smooth values of n² + 1 and n² + n + 1 follow Dickman's law with exact local densities |
| [`exp744_smooth_shifted`](code/exp744_smooth_shifted/) | smooth shifted primes p − 1 and p + 1 follow Dickman's law with exact local densities |
| [`exp745_smooth_cubic`](code/exp745_smooth_cubic/) | smooth values of the cubics n³ + 2 and n³ − 3n + 1 follow Dickman's law with exact local densities |
| [`exp746_consecutive_smooth`](code/exp746_consecutive_smooth/) | consecutive smooth numbers n, n + 1: the finite-size correlation from exact joint local densities |
| [`exp747_reducible_smooth`](code/exp747_reducible_smooth/) | smooth values of the reducible quadratic n² − 1 = (n − 1)(n + 1) |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026smoothvalueslocaldic,
  author = {Jiang, Yindeng},
  title  = {Smooth values of polynomials and shifted primes at finite size: Dickman's law with exact local densities},
  note   = {Paper draft, December 7, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/smooth-values-local-dickman. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
