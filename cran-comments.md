# cran-comments.md

**Package:** fetwfe
**Version:** 1.57.0
**Date:** 2026-12-09

This is a feature-and-bugfix update. The previous CRAN release is 1.10.1
(published 2026-11-20, a test-only patch carrying 1.10.0's May 2026 code plus
test tolerance fixes for CRAN's MKL check, #541); the 1.11.0-1.56.18 versions
listed in `NEWS.md` are unreleased development.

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
- Tight Gaussian default standard errors (`se_type = "default"`), with the
  prior Cauchy-Schwarz bound (Theorem 6.4(c) of Faletto 2025) available via
  `se_type = "conservative"`.
- Response-scale equivariance for `fetwfe()` (except `fetwfe(gls = FALSE)`,
  #490) and `betwfe()`, and unit-free ridge stabilization under
  `add_ridge = TRUE` (#428).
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

## Test environments
- Local: macOS 27.2.1 (Apple Silicon), R 4.5.0 (`devtools::check(error_on = "note")`).
- R-hub (`mkl`): Fedora Linux 44 container, R-devel (4.7.0) with Intel MKL.
- macOS builder (`devtools::check_mac_release()`): macOS 26.6 (arm64), R 4.6.1 Patched.
- win-builder (`devtools::check_win_devel()`): Windows Server 2022 (x64), R-devel (2026-12-09 r91045 ucrt).

## R CMD check results
- Local macOS (R 4.5.0): `0 errors | 0 warnings | 0 notes`.
- R-hub `mkl` (R-devel 4.7.0 + MKL): `0 errors | 0 warnings | 0 notes`.
- macOS builder (R 4.6.1 Patched, arm64): `0 errors | 0 warnings | 0 notes`.
- win-builder (R-devel, x64): `0 errors | 0 warnings | 1 note`:
  - `checking CRAN incoming feasibility ... NOTE`: `Version jumps in minor (submitted: 1.57.0, existing: 1.10.1)`. Versions `1.11.0` through `1.56.18` in `NEWS.md` were unreleased GitHub development versions bumped per PR before adopting `.9000` development versioning; `1.57.0` is the next unused minor version.

## Reverse dependencies
`fetwfe` has no reverse dependencies on CRAN.

## Dependency and metadata changes since 1.10.1
- `mvtnorm` added to `Imports` (for analytic simultaneous confidence bands and
  multiplicity-adjusted p-values).
- `etwfe` and `fixest` added to `Suggests` (used in cross-package tests in
  `tests/testthat/test-known-answer-528.R`, guarded with
  `testthat::skip_if_not_installed()` and `testthat::skip_on_cran()`, so they
  run on CI rather than CRAN).
- `testthat` minimum raised from `>= 3.0.0` to `>= 3.2.0` (`Suggests`).
- `Depends` raised from `R (>= 4.1.0)` to `R (>= 4.4.0)` (matching CRAN's
  `Matrix` requirement; verified on CI `oldrel-2`).
- `URL` expanded to include the pkgdown documentation site
  (`https://gregfaletto.github.io/fetwfePackage/`).

## Other notes
- No compiled code; the package is pure R. No new system requirements.
- `debiasedATT()` and `debiasedATTWithSimulatedData()` are new internal
  functions, not exported in this release pending further validation (#527).
- Parallel `testthat` execution (`Config/testthat/parallel: true`) is disabled
  automatically in `tests/testthat.R` whenever `NOT_CRAN` is unset, so CRAN
  runs single-process.
- Longer-running regression and high-dimensional stress tests are guarded with
  `skip_on_cran()` (and run in full on CI where `NOT_CRAN=true`) to keep CRAN
  single-process check time well below 10 minutes.

---
Thank you for your time reviewing this submission.
