# The race between Σ_{p≤x} p^k and li(x^{k+1})

*Paper draft (3 pp.), December 10, 2026.* Author: Yindeng Jiang.

Logarithmic densities (under RH and LI) of the set where Σ p^k leads li(x^{k+1}), a pointwise explicit formula, and two transitions below k = 0.

**Status.** Draft; densities conditional on RH and LI; numerics pre-registered.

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
| [`exp644_prime_power_sums`](code/exp644_prime_power_sums/) | sums of pᵏ over primes against li(x^{k+1}): bias, sign changes and zeta-zero waves |
| [`exp687_prime_power_sums_k`](code/exp687_prime_power_sums_k/) | how often Σ pᵏ is ahead of li(x^{k+1}): densities to five digits, literature, and new exponents |
| [`exp750_prime_power_neg`](code/exp750_prime_power_neg/) | sums of pᵏ for −1 < k < 0 — term-dominance at k = −½, a sign change of the limiting constant near −0.544, and a wider literature check |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026primepowersums,
  author = {Jiang, Yindeng},
  title  = {The race between Σ_{p≤x} p^k and li(x^{k+1})},
  note   = {Paper draft, December 10, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/prime-power-sums. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
