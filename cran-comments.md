# cran-comments.md

**Package:** fetwfe
**Version:** 1.57.0
**Date:** 2026-12-08

This is a feature-and-bugfix update. The previous CRAN release is 1.10.1
(published 2026-11-20, carrying 1.10.0's code plus MKL test fixes); the
1.11.0-1.56.18 versions listed in `NEWS.md` are unreleased development.

## What's new since 1.10.1

### New functionality
- Cross-validated bridge penalty selection (`lambda_selection = "cv"`, now the
  default for `fetwfe()` and `betwfe()`).
- Simultaneous (family-wise) confidence bands via `simultaneousCIs()` (analytic
  multivariate normal and multiplier bootstrap, including high-dimensional
  `p >= NT` desparsified bootstrap bands for `fetwfe()`) and
  `ci_type = "simultaneous"` as the default across `catt_df`, `eventStudy()`,
  `cohortStudy()`, `print()`, `summary()`, `plot()`, and `tidy()`.
- Event-study fusion penalty (`fusion_structure = "event_study"` in `fetwfe()`
  and `genCoefs()`) and custom invertible `fusion_matrix` support in
  `fetwfe()`.
- New extractors `cohortStudy()` and `cohortTimeATTs()`.
- Expanded S3 methods for `twfeCovs()` (`summary()`, `tidy()`, `glance()`,
  `simultaneousCIs()`, and styled `print()`; `plot()` and `augment()` raise
  informative errors because they are intentionally undefined for `twfeCovs()`).
- Covariate-dependent cohort assignment (`assignment_type = "multinomial"` and
  `"ordered"`) and targeted sparsity options in `genCoefs()` and
  `simulateData()`.
- New vignettes: `fusion_structure_vignette`, `simultaneous_cis_vignette`, and
  `migrating_from_did_and_etwfe` (`fetwfe.Rmd` replaces `vignette.Rmd`).

### Key bug fixes and breaking changes
- Tight Gaussian default standard errors under Assumption (Psi-IF)
  (`se_type = "default"`), with the prior Cauchy-Schwarz bound available via
  `se_type = "conservative"`.
- Response-scale equivariance for `fetwfe()` and `betwfe()`, and unit-free ridge
  stabilization under `add_ridge = TRUE` (#428).
- Unit-order-invariant cross-validation fold assignment (#524).
- Non-unit-step time-code support (such as biennial, gapped, or `YYYYMM` codes)
  across `eventStudy()`, `simultaneousCIs()`, `cohortTimeATTs()`, and fit-time
  cohort bands (#506).
- `etwfe()` return class renamed from `"etwfe"` to `"fetwfe_etwfe"` to avoid S3
  method collisions with the `etwfe` package (#523).
- `q` restricted to `(0, 1]` in `fetwfe()`, `betwfe()`, and their
  `*WithSimulatedData()` wrappers (#606).
- Corrected BIC intercept scoring in `fetwfe()` and `betwfe()` (#590), fitted
  intercept in `augment()` (#591), factor-covariate unused-level and `NA`
  handling (#589), and always-named `catt_hats` vectors (#571).
- Simulation API updates: `R` deprecated in favor of `G` in `genCoefs()`,
  `genCoefsCore()`, and `simulateDataCore()` (and retained as a deprecated
  output slot), and `simulateData()` gained `seed = NULL` (drawing from the
  ambient RNG by default instead of reusing `coefs_obj$seed`).
- Minimum supported R version raised to `R (>= 4.4.0)` (#427).
- `debiasedATT` and `debiasedATTWithSimulatedData` are withheld from the
  exported API pending further validation (#527).

## Test environments
- Local: macOS 27.2.1 (Apple Silicon), R 4.5.0 (`devtools::check(error_on = "note")`: 0 errors | 0 warnings | 0 notes).
- R-hub (`mkl`): [PENDING pre-PR external check].
- macOS builder (`devtools::check_mac_release()`): [PENDING pre-PR external check].
- win-builder (`devtools::check_win_devel()`): [PENDING pre-PR external check].
- GitHub Actions matrix (`R-CMD-check.yaml` + `no-suggests.yaml`): macOS
  release, Windows release, Ubuntu release / devel / oldrel-1 / oldrel-2, and
  no-Suggests Ubuntu release — runs on PR targeting `main`.

## R CMD check results
Local macOS 27.2.1 (Apple Silicon), R 4.5.0: `0 errors | 0 warnings | 0 notes`.
[PENDING pre-PR external builder runs.]

## Reverse dependencies
`fetwfe` has no reverse dependencies on CRAN.

## Dependency and metadata changes since 1.10.1
- `mvtnorm` added to `Imports` (for analytic simultaneous confidence bands and
  multiplicity-adjusted p-values).
- `etwfe` and `fixest` added to `Suggests` (used in cross-package tests in
  `tests/testthat/test-known-answer-528.R`, guarded with
  `testthat::skip_if_not_installed()`).
- `testthat` minimum raised from `>= 3.0.0` to `>= 3.2.0` (`Suggests`).
- `Depends` raised from `R (>= 4.1.0)` to `R (>= 4.4.0)` (matching CRAN's
  `Matrix` requirement; verified on CI `oldrel-2`).
- `URL` expanded to include the pkgdown documentation site
  (`https://gregfaletto.github.io/fetwfePackage/`).

## Other notes
- No compiled code; the package is pure R. No new system requirements.
- Parallel `testthat` execution (`Config/testthat/parallel: true`) is disabled
  automatically in `tests/testthat.R` whenever `NOT_CRAN` is unset, so CRAN
  runs single-process.

---
Thank you for your time reviewing this submission.
