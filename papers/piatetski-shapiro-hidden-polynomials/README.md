# Hidden reducible polynomials in ⌊n^{3/2}⌋ and the prime-counting heuristic

*Paper draft (5 pp.), November 12, 2026.* Author: Yindeng Jiang.

Explains the 0.74% prime deficit in ⌊n^{3/2}⌋ by exact reducible-polynomial stretches, proves the N^{3/4} count of such n, and repairs the heuristic.

**Status.** Draft; the main count is a theorem; the prime statements are conjectural and numerical.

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
| [`exp269_ps_sequences`](code/exp269_ps_sequences/) | a fixed, natural, non-polynomial pattern on which the Hardy–Littlewood heuristic fails at reasonable heights. Primes in ⌊n^{3/2}⌋ fall 0.74% short of the heuristic for n ≤ 10⁹ (1.3% below 10⁸; −24σ with a separate noise… |
| [`exp270_ps_residual`](code/exp270_ps_residual/) | the remaining deficit in primes of ⌊n^{3/2}⌋ comes from small primes acting through the hidden polynomial. With exact divisibility by m = round(√n) and by the primes ≤ 30–100, the prediction fits fresh data to +0.008% (+0.8σ),… |
| [`exp271_ps_kappa`](code/exp271_ps_kappa/) | the N^{3/4} law for the prime deficit in ⌊n^{3/2}⌋. The forced-composite count is (2/3)√(8/3)·N^{3/4} (proved; checked to 5 digits); the averaged local factors give κ = −1.8710; fresh primes to 10¹⁰ fit the exact-residue model… |
| [`exp272_kappa_gap`](code/exp272_kappa_gap/) | the 4.5% gap in κ comes from secondary stretches around n ≈ (m ± ⅓)² and (m ± ½)². There the leftover r is tied to m's prime factors, which the κ derivation assumed it was not. Adding them gives κ ≈ −1.937 ± 0.02, against the… |
| [`exp273_window_terms`](code/exp273_window_terms/) | the window terms of κ, derived. Near n ≈ (P/q)² with P = qm + j, a_n = (N − R)/(2q³) + k exactly, so the primes of P see a shared small residue, and the special primes {2, 3} ∪ primes(q) are coupled to R for every P. With… |

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026piatetskishapirohidd,
  author = {Jiang, Yindeng},
  title  = {Hidden reducible polynomials in ⌊n^{3/2}⌋ and the prime-counting heuristic},
  note   = {Paper draft, November 12, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/piatetski-shapiro-hidden-polynomials. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
