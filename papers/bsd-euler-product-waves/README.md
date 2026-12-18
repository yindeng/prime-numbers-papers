# How Birch and Swinnerton-Dyer's Euler products converge

*Paper draft (7 pp.), December 17, 2026.* Author: Yindeng Jiang.

The error in Birch and Swinnerton-Dyer's original growth law ∏_{p≤x} #E(F_p)/p ~ C(log x)^r, with Goldfeld's constant C, comes in layers: a mean-zero 1/log x wave of the zeros of L(E, s), then an x^{−1/4} wave of the zeros of L(Sym²E, s) and ζ(s) from the same prime squares that produce Goldfeld's √2. Both are tested with no fitted parameter on 48 curves of ranks 0–4, with all primes up to 10⁸.

**Status.** Draft; the expansion is a heuristic derivation assuming the Riemann hypothesis for three L-functions (error terms not written out), and the numerical tests were pre-registered. Not yet independently verified.

## Contents

| Path | What |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper |
| [`source/`](source/) | LaTeX source (`paper.tex` is the main file), the figures and `make_figs.py`, which draws them from the recorded outputs |
| [`code/`](code/) | Code, recorded outputs and pre-registration files of the computations the paper cites, one folder per computation |
| [`lib/`](lib/) | The parts of the author's shared library (`primelab`) that this code uses, with their tests |

## Build the PDF

```bash
make pdf      # runs pdflatex twice in source/ and copies the result to paper.pdf
cd source && python3 make_figs.py    # optional: redraw the figures (about 1 minute)
```

Needs a TeX Live installation with the standard AMS packages, `geometry`, `booktabs`, `graphicx` and `xurl` (on Debian/Ubuntu: `texlive-latex-extra texlive-science texlive-fonts-recommended`).

## Reproduce the computations

Requirements: Python 3.10+ with the packages in [`../../requirements.txt`](../../requirements.txt), `cypari2` (PARI/GP 2.19, for curve selection, L-values and zeros), and `gcc` with OpenMP.

```bash
make -C lib test     # run the library tests
```

Computations are cited in the paper as "experiment N" or "exp. N"; the code of computation N is in `code/expN_*`. Each folder has a README with the commands that were run, their running times, and which output file each command writes. The outputs are committed, so the grading scripts can be rerun without repeating the products to 10⁸ (86 min) or the symmetric-square zeros (2.5 h).

| Computation | Topic |
|---|---|
| [`exp776_bsd_product`](code/exp776_bsd_product/) | the partial Euler products of 48 curves to 10⁸ against Goldfeld's constant and the zero wave of L(E, s) |
| [`exp777_bsd_sym2_wave`](code/exp777_bsd_sym2_wave/) | the leftover of exp 776 against the x^{−1/4} wave of the zeros of L(Sym²E, s) and ζ(s) |

## Notes on the recorded files

- The recorded outputs carry no library commit line. Experiment 777's scripts use `lib/primelab/bsdprod.py`, whose functions are the ones in `lib/` here; experiment 776's analysis code is self-contained in its folder.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers of the working notebook) removed.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026bsdeulerproductwaves,
  author = {Jiang, Yindeng},
  title  = {How Birch and Swinnerton-Dyer's Euler products converge},
  note   = {Paper draft, December 17, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/bsd-euler-product-waves},
  year   = {2026}
}
```
