# Why Goldbach counts vary less than the pair formula predicts: a four-point term and Hardy–Littlewood's negative variance on long windows

*Paper draft (6 pp.), November 7, 2026.* Author: Yindeng Jiang.

Accounts for the shortfall as the sum of the four-point term B and a negative term from Hardy–Littlewood pair means at separations comparable to N (the negative variance of long windows), with pre-registered forecasts.

**Status.** Draft; numerical and heuristic; not refereed.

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
| [`exp173_two_prime_wobble`](code/exp173_two_prime_wobble/) | The two-prime wobble — exp 171's consistent formula predicts prime pairs across shifts with no fitted constant; Goldbach sits a steady 11% below it |
| [`exp190_flip_decomposition`](code/exp190_flip_decomposition/) | Exp 188's flip rule confirmed on fresh numbers: within a class of equal offsets pairs keep Goldbach's shortfall, between classes they overshoot by the same amount (registered "flip confirmed"; differences overshoot slightly,… |
| [`exp193_zeros_dial`](code/exp193_zeros_dial/) | Zeros dial for Goldbach's deficit: fake partners whose density follows the zeta zeros up to height T carry almost none of the shortfall up to T = 1000, and about a tenth at T = 3000–10⁴ where the comparison starts to be… |
| [`exp207_parallelogram_count`](code/exp207_parallelogram_count/) | Prime parallelograms in Goldbach's shortfall region. Raw counts fit Hardy–Littlewood's 4-point law to 3·10⁻⁴, far too coarse to see the deficit (4·10⁻⁶ of the count). In the centred count, HL's own 4-point structure at the… |
| [`exp210_b_zdepth`](code/exp210_b_zdepth/) | exp 207's 4-point correction $B$ against centring depth $z$ at two heights: the height dependence crosses from falling ($z=7$, ratio 0.917 ± 0.007) to rising ($z=31$, 1.108 ± 0.009), so exp 209's flat $z=13$ is a crossing… |
| [`exp211_b_asymptotic`](code/exp211_b_asymptotic/) | how exp 207's 4-point correction $B$ depends on $N$, on paper. It is a Montgomery–Soundararajan-type secondary term: $B\cdot\mathrm{diag}/2N^2 = (\tfrac38\ln2+\alpha_\Phi(z))\ln N+\beta(z)$, with $\alpha_\Phi$ small and… |
| [`exp212_b_cent197`](code/exp212_b_cent197/) | exp 207's 4-point correction $B$ in exp 197's exact per-N centring. Same law as exp 211 with no centring depth ($B\cdot\mathrm{diag}/2N^2=\tfrac38\ln2\cdot\ln N-0.339$; diagonal profile identically zero), so $B$ is past its… |
| [`exp213_b_proof`](code/exp213_b_proof/) | exp 211's law for $B$ as a proof sketch. The $-0.002$ offset was a missed boundary term (now derived and confirmed at new depths), the Mellin step is made precise with remainder $O(N^{-1/4+\varepsilon})$, and the reduction to… |
| [`exp219_gap_scaling`](code/exp219_gap_scaling/) | fine $d$ bins over narrow $N$ bands show that per-$d$-bin $D_4$ is dominated by fluctuations the $N$-block jackknife does not capture (adjacent bins swing by ±0.03, 6–8× $B$, with stated errors ~0.002), so exp 218's… |
| [`exp220_gap_groups`](code/exp220_gap_groups/) | gap-group errors overstate and $N$-block errors understate the noise of per-$d$-bin $D_4$. Cross-height scatter, a lower bound because the heights share gaps and near pairs, puts the real error at no less than 4–9× $N$-block… |
| [`exp221_gap_cov`](code/exp221_gap_cov/) | the gap-level noise of $D_4$ is the far window's pair-correlation error. Its covariance follows a Gaussian spectral formula (checked on 220 disjoint windows), errors are calibrated (χ²/dof 0.70), and, post hoc, $D_4$ in every… |
| [`exp222_pair_predict`](code/exp222_pair_predict/) | at a new height ($N\in[4\cdot10^6,4.4\cdot10^6)$), prime pairs alone predict $D_4$'s shape over $d$ (correlation 0.992, agreement within 0.0002 for $d\le0.01N$). The registered test narrowly fails (21 of 24 cells within 0.003;… |
| [`exp223_near_pairs`](code/exp223_near_pairs/) | the centred Goldbach shortfall is Hardy–Littlewood's 4-point crossed-link term, partly cancelled because HL's pair means give a negative variance for the prime count of (N/2, N). With the near window's pair term added, the… |
| [`exp225_window_theory`](code/exp225_window_theory/) | the long-range part of the Goldbach shortfall in closed form. HL's implied variance of the far window's prime count is (log(2/π) − γ)·N/2; the true one comes from the zeta zeros; their gap, over a diagonal ≈ 2(ln²N − 2 ln N +… |
| [`exp226_shortfall_forecast`](code/exp226_shortfall_forecast/) | the centred Goldbach shortfall forecast without counting at a new height (N ∈ [6, 6.6]·10⁶) passes its registered test (UP +0.0103 vs +0.0068 ± 0.0096; TOTAL +0.0270 vs +0.0135 ± 0.022; B to 0.3%), but the band is wider than… |
| [`exp227_pooled_bands`](code/exp227_pooled_bands/) | the shortfall account pooled over eighteen 10% bands. The long-range cancellation is detected ($D_{173}-B=-0.0098\pm0.0040$ over 18 bands, 14/18 negative, against $-0.0108$ predicted) and the genuinely 4-point remainder is… |

The paper mentions one earlier computation (a residual in the variance of prime-pair counts) whose code is not part of this repository.

## Notes on the recorded files

- Output files start with a line `# primelab commit <sha>` naming the commit of the author's private working repository that produced them; those commits are not public. The library copy in `lib/` contains the same functions; changes to it after a run were bug fixes recorded in its README or new options.
- Pre-registration files (`pred*.txt`) were committed before the runs they describe. They are reproduced here with internal cross-references (issue numbers and to-do items of the working notebook) removed; references to other computations by number point to folders in `code/` where those are part of this paper.
- File names keep the computation numbers they were written with, because the scripts refer to one another by name.

## Cite

```bibtex
@unpublished{jiang2026goldbachvarianceshor,
  author = {Jiang, Yindeng},
  title  = {Why Goldbach counts vary less than the pair formula predicts: a four-point term and Hardy–Littlewood's negative variance on long windows},
  note   = {Paper draft, November 7, 2026. https://github.com/yindeng/prime-numbers-papers/tree/main/papers/goldbach-variance-shortfall. Archived at Zenodo, doi:10.5281/zenodo.25105743},
  year   = {2026}
}
```
