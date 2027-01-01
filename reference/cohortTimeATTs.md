# Per-(cohort, time) average treatment effects

Extracts the fully disaggregated treatment-effect estimates from a
fitted FETWFE / ETWFE / BETWFE object: one row for every
`(cohort, time)` cell, with no averaging over cohorts or over event
time. This is the finest-grained view of the estimated effects — the
`num_treats` underlying parameters themselves — complementing
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
(which averages each cohort's cells over time) and
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
(which averages over cohorts at each event time).

Like
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
this accessor is not available for
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
objects: that estimator has a single treatment-effect parameter per
cohort (no per-time disaggregation), so its finest granularity is
already
[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md).

Standard errors are recomputed at call time from the fit's stored design
(the same machinery
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
uses; nothing is added to the fitted object). Under
`se_type = "default"` or `"conservative"` they are
\\\sqrt{\sigma\_\varepsilon^2 \\ \psi' G^{-1} \psi / (NT) + v_3}\\,
where \\v_3\\ is the variance from the estimated covariate means of the
cohorts (0 without covariates; see `att_se` in
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
The standard errors of a cohort with a single unit leave out the error
in that cohort's average covariates, so they are too small if its
effects vary with the covariates. On a fit made with
`se_type = "cluster"` the cluster-robust sandwich replaces the first
term, as in
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md).
Because each cell is a single cohort-time parameter, the
cohort-probability sampling variance that contributes to
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)'s
pooled standard errors is identically zero here.

Confidence intervals and p-values are *pointwise* \\1 - \alpha\\ Wald
quantities (`estimate +/- z * se`). For simultaneous (family-wise) bands
over the cell family, use
`simultaneousCIs(result, family = "all_post_treatment")`.

## Usage

``` r
cohortTimeATTs(result, alpha = NULL)
```

## Arguments

- result:

  A fitted object from
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  or
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (or their `*WithSimulatedData()` wrapper analogs, which return the
  same classes).
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  objects are not supported (see Description).

- alpha:

  Numeric in `(0, 1)`; the pointwise confidence level is `1 - alpha`.
  Defaults to the `alpha` stored on the fit.

## Value

A data frame with class `c("cohortTimeATTs", "data.frame")` containing
one row per `(cohort, time)` treatment-effect cell, sorted by cohort
then time, with columns:

- cohort:

  Character; the cohort label (the calendar time at which the cohort
  first received treatment), matching
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md).

- time:

  Numeric; the time value of the cell: the panel's time value `e`
  periods after the cohort's adoption, where the event time
  `e = 0, 1, ...` counts periods along the sorted time values. Real
  panels carry their actual time values. For synthetic
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  /
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  fixtures (whose panel runs `1, ..., T`) this coincides with the
  1-based panel-time index.

- estimate:

  Numeric; the cell's ATT estimate.

- se:

  Numeric; the pointwise standard error. `NA` when standard errors are
  unavailable — the fit computed none (`calc_ses` is `FALSE`), the Gram
  matrix on the selected support is singular, or the penalty zeroed the
  *entire* treatment block (no cells selected, so there is no support to
  recompute the Gram from; this matches
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)).
  Otherwise `0` for a cell zeroed out by the fusion/bridge penalty while
  other cells survive
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)).

- ci_low, ci_high:

  Numeric; the pointwise `1 - alpha` Wald bounds
  `estimate -/+ qnorm(1 - alpha/2) * se`. `NA` when `se` is `NA`;
  otherwise `(0, 0)` for a zeroed-out cell.

- p_value:

  Numeric; the two-sided pointwise Wald p-value
  `2 * pnorm(-|estimate / se|)`. `NA` when `se` is `0` or `NA`.

- selected:

  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  only.) Logical; `TRUE` when the bridge penalty left the cell's
  estimate nonzero. Absent for
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  which does not perform selection.

Use `tidy(cohortTimeATTs(result))` (with the `broom` package loaded) to
reshape to broom convention; see
[`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md).

## Details

The cell standard error is computed from `psi`, the cell's row of the
(selected) treatment-effect design — for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
the relevant row of the inverse fusion transform \\D^{-1}\\ in the
transformed (theta) coordinate space, for
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
/
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
a unit selector in the original (beta) coordinate space restricted to
the selected support. It is never gated on the point estimate: a cell
whose estimate is exactly zero because the penalty zeroed it out has an
all-zero `psi`.

## See also

[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
for the per-cohort (time-averaged) accessor;
[`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
for the per-event-time (cohort-averaged) accessor;
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
for simultaneous (family-wise) bands over the cell family
(`family = "all_post_treatment"`);
[`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
for broom-shape translation.

## Examples

``` r
if (FALSE) { # \dontrun{
  coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
  dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
  res <- fetwfeWithSimulatedData(dat)
  cta <- cohortTimeATTs(res)
  cta
  # Broom-shape translation:
  if (requireNamespace("broom", quietly = TRUE)) {
    broom::tidy(cta)
  }
} # }
```
