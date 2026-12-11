# Semiprimes in short intervals: a no-fit variance law, its large-x limit, and an entropy law for the prime–semiprime covariance

*Paper draft (9 pp.), November 9, 2026.* Author: Yindeng Jiang.

A no-fit prediction for the short-interval variance of integers with k prime factors (k ≤ 4), matching 95 of 96 measured cells, its large-x limit, and an entropy law for the prime–semiprime covariance.

**Status.** Draft; heuristic and numerical, with two proofs; not refereed.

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
| [`exp124_two_dial_pairs`](code/exp124_two_dial_pairs/) | Two-dial pair correlations of z^Ω — a two-variable singular series that contains Hardy–Littlewood, with an exact 1/log x correction |
| [`exp126_zmeasure`](code/exp126_zmeasure/) | The Hardy–Littlewood route reproduces the z-measure below the square-root barrier — size-complete one-swap variance = Thoma one-point law, to 15 digits |
| [`exp129_one_swap_identity`](code/exp129_one_swap_identity/) | The one-swap curve *is* the z-measure's one-point law — a term-by-term proof, and the extension to complex dials |
| [`exp130_integer_limit`](code/exp130_integer_limit/) | Integer window variances approach the z-measure limit — the heuristic link of H15 tested from 10⁹ to 10¹⁷ |
| [`exp133_finite_x`](code/exp133_finite_x/) | The finite-height gap — integer window variances of $z^{\Omega}$ match the one-swap line sum built from real primes |
| [`exp137_beta_test`](code/exp137_beta_test/) | Registered test of the finite-x one-swap rule — long windows pass; short windows expose an offset (aliasing) effect in the measurement, not in the rule |
| [`exp202_two_swap`](code/exp202_two_swap/) | The two-swap term of H15 — the recipe's r-swap terms are the z-measure's r-coordinate terms (exact for k ≤ 5), and the one-swap curve above θ = ½ is the first Bonferroni term |
| [`exp229_semiprime_variance`](code/exp229_semiprime_variance/) | the semiprime short-window variance law from the $z^\Omega$ dial |
| [`exp231_semiprime_limit`](code/exp231_semiprime_limit/) | the large-x law of the semiprime window variance |
| [`exp233_semiprime_pairs`](code/exp233_semiprime_pairs/) | semiprime pairs n, n+h, from the two-dial singular series |
| [`exp234_entropy_theorem`](code/exp234_entropy_theorem/) | the entropy law as a function-field theorem; covariances of primes with Ω = k counts |
| [`semiprime_fflimit_check.py`](code/semiprime_fflimit_check.py) | Numerical check for the function-field theorem: prints sup |F_n − G| over 16 points (`python3 code/semiprime_fflimit_check.py`) |

The paper also mentions an earlier exploratory computation of the semiprime window variance whose code is not part of this repository.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026semiprimevariance,
  author = {Jiang, Yindeng},
  title  = {Semiprimes in short intervals: a no-fit variance law, its large-x limit, and an entropy law for the prime–semiprime covariance},
  note   = {Paper draft, November 9, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/semiprime-variance. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
