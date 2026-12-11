# How often does n² + 1 have a prime factor larger than n? The second-order constant, in closed form and tested

*Paper draft (4 pp.), December 10, 2026.* Author: Yindeng Jiang.

Under Bateman–Horn, the share of n with P⁺(f(n)) > n for quadratic f is ln 2 plus explicit 1/ln f and 1/ln² f corrections; the constants are given in closed form and tested.

**Status.** Draft; the closed forms are a proof draft checked by machine; numerical tests pre-registered.

## Contents

| Path | What |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper |
| [`source/`](source/) | LaTeX source (`paper.tex` is the main file) |
| [`code/`](code/) | Code, recorded outputs and pre-registration files of the computations the paper cites, one folder per computation |

## Build the PDF

```bash
make pdf      # runs pdflatex twice in source/ and copies the result to paper.pdf
```

Needs a TeX Live installation with the standard AMS packages, `geometry`, `booktabs`, `hyperref` and `xurl` (on Debian/Ubuntu: `texlive-latex-extra texlive-science texlive-fonts-recommended`).

## Reproduce the computations

Requirements: Python 3.10+ with the packages in [`../../requirements.txt`](../../requirements.txt), and for the C programs `gcc` with OpenMP.

Computations are cited in the paper as "experiment N" or "exp. N"; the code of computation N is in `code/expN_*`. Each folder has a README with the commands that were run, their running times, and which output file each command writes. Commands are run from the paper folder unless they `cd` into the computation folder. Most outputs are small and committed, so the grading and analysis scripts can be rerun without repeating the long counts.

| Computation | Topic |
|---|---|
| [`exp658_largest_factor`](code/exp658_largest_factor/) | the largest prime factor of n²+1 |
| [`exp659_cofactor_constant`](code/exp659_cofactor_constant/) | closed form for the n²+1 cofactor constant K |
| [`exp685_quadratic_largest_factor`](code/exp685_quadratic_largest_factor/) | the largest-factor constant K for n²+1 and n²+n+1, with a literature check |
| [`exp690_real_quadratic_lpf`](code/exp690_real_quadratic_lpf/) | the next term in the largest-prime-factor law for n² + bn + c, and the first real-quadratic test |
| [`exp694_nonmonic_lpf`](code/exp694_nonmonic_lpf/) | largest prime factor of non-monic quadratics: a double-count in the model, and a class-number-2 test |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026quadraticlargestprim,
  author = {Jiang, Yindeng},
  title  = {How often does n² + 1 have a prime factor larger than n? The second-order constant, in closed form and tested},
  note   = {Paper draft, December 10, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/quadratic-largest-prime-factor. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
