# Correlations of singular series for a fixed prime pair: the remainder after the cusp models tends to zero

*Proof draft (42 pp.), October 16, 2026; revised October 29 and 31, 2026.* Author: Yindeng Jiang.

A proof written for specialists, with an appendix documenting the numerical checks of its identities and constants.

**Status.** Draft of a proof; not yet independently verified.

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
| [`exp07_proof_attempt`](code/exp07_proof_attempt/) | literature review and proof attempt for the variance law of prime patterns |
| [`exp09_pair_law`](code/exp09_pair_law/) | A proof draft of the variance law for prime pairs |

Appendix C of the paper lists which script tests which identity; paths there are relative to `code/exp09_pair_law/`. The certified values of the constants are produced by `source/numerics/certified_constants.py`. `exp07_proof_attempt` is the computation of R_D(H) quoted in the introduction.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026singularseriespairla,
  author = {Jiang, Yindeng},
  title  = {Correlations of singular series for a fixed prime pair: the remainder after the cusp models tends to zero},
  note   = {Proof draft, October 16, 2026; revised October 29 and 31, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/singular-series-pair-law. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
