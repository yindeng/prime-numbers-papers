# The constants in the prime pair error conjecture

*Paper draft (10 pp.), October 2026.* Author: Yindeng Jiang.

Numerical and heuristic evidence that the Hardy–Littlewood prime-pair error E(X,h) behaves across shifts like a Gaussian with variance ½𝔖(h)X log²X, giving c₃ = ½ in the Chou–Haag–Huryn–Ledoan conjecture and c₆ = √(π/8) for Vaughan's L¹ constant.

**Status.** Draft; numerical and heuristic. Part of the code is included; the rest and the large data files are available from the author.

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
| [`exp29_shift_distribution`](code/exp29_shift_distribution/) | The distribution over the shift h of the Hardy–Littlewood pair error |
| [`exp30_full_range`](code/exp30_full_range/) | The pair error over the full shift range 0 < h < X, and the mean square E(N) |
| [`exp31_fourier_side`](code/exp31_fourier_side/) | Where the ½ comes from: the Fourier side of Var_h E(X,h) |

Only part of the code is included: the per-block pair-count sieve, the block analysis and model comparison (`exp29_shift_distribution`), the full-range model (`exp30_full_range`) and the Fourier-side moments (`exp31_fourier_side`). Some auxiliary programs, the per-block pair counts for h ≤ 10⁵ at X = 4·10⁹ and the FFT data at X = 2²² are available from the author.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026primepairerrorconsta,
  author = {Jiang, Yindeng},
  title  = {The constants in the prime pair error conjecture},
  note   = {Paper draft, October 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/prime-pair-error-constants. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
