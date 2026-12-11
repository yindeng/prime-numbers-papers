# Prime factors of shifted primes at finite height: an extra-factor law and a second-order term in Pomerance's density

*Paper draft (7 pp.), November 9, 2026.* Author: Yindeng Jiang.

The number and size of prime factors of p + a at heights 10⁹–10¹⁸ from one Hardy–Littlewood object: an extra-factor law for Ω(p+2) and a second-order term in Pomerance's density of shifted primes with a large prime factor.

**Status.** Draft; heuristic and numerical; not refereed.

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
| [`exp232_shifted_omega`](code/exp232_shifted_omega/) | the law of $\Omega(p+2)$ over primes |
| [`exp235_fixed_size_shape`](code/exp235_fixed_size_shape/) | the shape of the law of $\Omega(p+2)$ at a fixed size of $p$ |
| [`exp236_large_factor`](code/exp236_large_factor/) | how often $p+2$ has a large prime factor |
| [`exp237_shift_constant`](code/exp237_shift_constant/) | the second-order constant $K_a$ for large prime factors of $p+a$ |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026shiftedprimefactors,
  author = {Jiang, Yindeng},
  title  = {Prime factors of shifted primes at finite height: an extra-factor law and a second-order term in Pomerance's density},
  note   = {Paper draft, November 9, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/shifted-prime-factors. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
