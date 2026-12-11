# Thue–Morse along the dilations a = 2^k ± 1: exact decay rates

*Paper draft (3 pp.), November 30, 2026.* Author: Yindeng Jiang.

Exact linear recurrences for the Thue–Morse correlations Σ t(n)t(an) with a = 2^k ± 1, and hence exact exponential decay rates.

**Status.** Proof draft; not yet independently verified.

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
| [`exp370_tm_dilations`](code/exp370_tm_dilations/) | Thue–Morse along dilations. Thue–Morse is not blind to multiplication. For 450 of the 500 odd a up to 1001, the correlation E[t(n)t(an)] decays more slowly than a coin would, often much more slowly: a = 13 like N^{−0.23}, a =… |
| [`exp494_tm_powers_of_two`](code/exp494_tm_powers_of_two/) | Thue–Morse along the dilations a = 2^k ± 1. Each block of k bits gains a factor of about 2^1.52 by k = 16 (not yet 3 = 2^1.585), but the gain is still rising like 1/k, and a post-hoc fit extrapolates to 1.58 ≈ log₂ 3 |
| [`exp496_tm_krylov`](code/exp496_tm_krylov/) | the exact decay rate of Thue–Morse along a = 2^k ± 1. The automaton's start state lives in a (k+1)- or (k+2)-dimensional subspace, the rate is the largest root of z^{k+1} − z + 2 (for 2^k + 1) or of z^{k+1} ± (z + 2) (for 2^k… |
| [`exp498_tm_krylov_all`](code/exp498_tm_krylov_all/) | the Thue–Morse dilation automaton's start subspace for all odd a ≤ 1001. A mirror symmetry of the carries confines the start state to (a + 3)/2 dimensions, and for 481 of 500 values of a it fills all of them. The tiny… |
| [`exp500_tm_irreducible`](code/exp500_tm_irreducible/) | the Thue–Morse dilation polynomials are irreducible, so the dominant root always occurs. For a = 2^k + 1 this completes the argument that k × rate → log₂ 3 |
| [`exp501_tm_mersenne_proof`](code/exp501_tm_mersenne_proof/) | a proof (draft) of the 2^k − 1 Thue–Morse dilation polynomial. With exps 496 and 500, both families a = 2^k ± 1 now have k × rate → log₂ 3 by argument, not only numerically |
| [`exp502_tm_defect`](code/exp502_tm_defect/) | the dimension-losing values of a stop at 195. Up to 2001, only 51, 69, 81, 105 and 195 (besides 2^k ± 1) make the Thue–Morse dilation automaton lose a dimension, and in each case the cause is a second fixed vector |
| [`exp505_tm_scalar_rate`](code/exp505_tm_scalar_rate/) | the Thue–Morse dilation correlation itself, not just the automaton's state, decays at the exact trinomial rate for a = 2^k ± 1 |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026thuemorsedilations,
  author = {Jiang, Yindeng},
  title  = {Thue–Morse along the dilations a = 2^k ± 1: exact decay rates},
  note   = {Paper draft, November 30, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/thue-morse-dilations. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
