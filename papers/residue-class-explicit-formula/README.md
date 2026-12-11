# An explicit formula with branch cuts for integers composed of primes in a residue class, and the variance of their counts in short intervals

*Paper draft (11 pp.), October 20, 2026.* Author: Yindeng Jiang.

Under GRH, an explicit formula with slit integrals for integers all of whose prime factors are ≡ 1 mod q, its consequence for short-interval variances, and a measured near-coincidence term in the mixed form factor of zeros of different L-functions.

**Status.** Draft; theorems conditional on GRH, checked by automated referees, not yet independently verified. Only part of the code is included; the rest is available from the author.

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
| [`exp79_perron_lines_residue_class`](code/exp79_perron_lines_residue_class/) | Perron lines for the residue-class system $p\equiv1\pmod 5$: how much of the fluctuation lies left of a given abscissa |

Only the Perron-line computation for p ≡ 1 mod 5 is included (`exp79_perron_lines_residue_class`; its scripts keep the scratch number 75 in their names). The code of the other computations cited in the paper's Reproduction section, including `twozero.py`, is available from the author.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026residueclassexplicit,
  author = {Jiang, Yindeng},
  title  = {An explicit formula with branch cuts for integers composed of primes in a residue class, and the variance of their counts in short intervals},
  note   = {Paper draft, October 20, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/residue-class-explicit-formula. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
