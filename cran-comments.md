## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* "Possibly misspelled words in DESCRIPTION: Rohde, et, al" are the author
  name and "et al." of the cited paper, Rohde et al. (2024).

## Test environments

* Local: Windows 11, R 4.6.2 (`R CMD check --as-cran --run-donttest` on the
  built tarball `mostr_0.4.5.tar.gz`, including building `vignettes/mostr.Rmd`).
* win-builder: R-devel (2026-12-18 r91115) and R-release (4.6.2).
* GitHub Actions: Ubuntu (R-release and R-devel), Windows (R-release) and
  macOS (R-release), with `--as-cran`; the compiled code's tests (including
  the Sobol' RQMC kernel and SOP parity tests) under the address and
  undefined-behaviour sanitizers and under Valgrind on Ubuntu.

## Bundled third-party copyright notices

* `src/sobol_jk256.h` contains Joe-Kuo (2008) Sobol' direction numbers
  (dimensions 2..256, derived from `new-joe-kuo-6.21201`), copyrighted by
  Frances Y. Kuo and Stephen Joe under the 3-clause BSD license (GPL-compatible).
  Both are listed in `Authors@R` with roles `ctb` and `cph`. The full
  copyright notice, conditions, and disclaimer are included in
  `inst/COPYRIGHTS`, referenced via `Copyright: file inst/COPYRIGHTS` in
  `DESCRIPTION`.

## Examples

All examples run. The `\donttest{}` part of `?mostm` fits a Bayesian model
with 'rmsb', whose Stan sampling takes about 60 seconds; it is guarded by
`requireNamespace("rmsb", quietly = TRUE)`. The other `\donttest{}` parts
refit the model to bootstrap resamples and take a few seconds each.

## Method references

The methods are described in Rohde MD, French B, Stewart TG, Harrell FE Jr
(2024). "Bayesian Transition Models for Ordinal Longitudinal Outcomes."
Statistics in Medicine, 43(18), 3539-3561 <doi:10.1002/sim.10133>, cited in
the Description field.
