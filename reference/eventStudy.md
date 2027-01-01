# Compute pooled event-time treatment-effect estimates

For a fitted object from
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
[`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
or
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
computes the pooled event-time treatment-effect estimates `tau_E(e)`,
defined as cohort-weighted averages of the cell-level treatment-effect
estimates at each post-treatment event time `e = t - g`, the number of
periods since the cohort's first treated period (`t` and `g` are
periods, counted along the sorted values of the time variable, so `e`
counts periods whatever the time coding). Weights are cohort-size
weights: the sample's cohort shares, as in
`did::aggte(type = "dynamic")`, or the shares in `indep_counts` when the
fit was given them.

Standard errors combine three terms, mirroring the package's existing
overall-ATT SE machinery: `var_1(e)` from regression-coefficient noise
(computed via the same `gram_inv` machinery the package uses for cohort
SEs, or the cluster-robust sandwich under `se_type = "cluster"`),
`var_2(e)` from cohort-probability noise (analog of the existing
`getSecondVarTermOLS` / `getSecondVarTermDataApp` machinery, with the
multinomial Jacobian restricted to cohorts valid at event time `e`), and
`var_3(e)` from the estimated covariate means of the cohorts (0 without
covariates; see `att_se` in
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)).
A cohort with a single unit adds nothing to `var_3(e)`, so standard
errors are too small at event times that rest on such a cohort if its
effects vary with the covariates. Combined as
`sqrt(var_1 + var_2 + var_3)` by default (asymptotically exact for the
cohort sample proportions that the package uses as weights; shown in a
revision of Faletto (2025) in preparation, see
[`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md));
the conservative Cauchy-Schwarz bound
`sqrt(var_1 + var_3) + sqrt(var_2)` is available via
`se_type = "conservative"` (Theorems 6.4(c) and C.1(h) of Faletto 2025;
arXiv v4 omits `var_3`). When `indep_counts` was supplied at fit time,
the tight formula applies regardless of `se_type` (two-sample regime,
Theorem 6.4(b)).

## Usage

``` r
eventStudy(x, alpha = NULL, ci_type = NULL)
```

## Arguments

- x:

  A fitted object of class `"fetwfe"`, `"fetwfe_etwfe"`, or `"betwfe"`.

- alpha:

  (Optional) Significance level for confidence intervals. Defaults to
  `x$alpha` (the alpha used at fit time).

- ci_type:

  (Optional) Character; one of `"simultaneous"` or `"pointwise"`, or
  `NULL` (default). Controls whether the returned `ci_low` / `ci_high`
  are the event-study-family simultaneous (family-wise, uniform) band or
  the per-event-time pointwise Wald intervals. `NULL` inherits the fit's
  stored `ci_type` (so a fit made with the default
  `ci_type = "simultaneous"` yields simultaneous event-study bands,
  which `print` / `summary` / `plot` then display). The `se` column is
  the same under both settings; the interval bounds, their
  critical-value multiplier, and the `p_value` differ (under
  `"simultaneous"` the `p_value` is the multiplicity-adjusted dual of
  the band, under `"pointwise"` the per-effect Wald p-value; \#200).

  **High-dimensional (`p >= NT`):** the `"simultaneous"` band here is
  the analytic post-selection band on the selected support (or `NA`
  bounds on a `gls = FALSE` fit), *not* the uniformly-valid desparsified
  band. For the valid high-dimensional event-study band on a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit, call
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  with `family = "event_study"`, `method = "bootstrap"` (a desparsified
  multiplier bootstrap; see *High-dimensional (`p >= NT`) bands* there
  for the conditions). No valid high-dimensional band exists for the
  other estimators.

## Value

A data frame with class `c("eventStudy", "data.frame")` and columns:

- event_time:

  Integer; event time `e = t - g`, the number of periods since the
  cohort's first treated period, for each `e` from 0 to `T - 2` that at
  least one cohort reaches, so the frame can have fewer than `T - 1`
  rows.

- n_cohorts:

  Integer; number of cohorts contributing to the pooled estimate at
  event time `e`.

- estimate:

  Numeric; the pooled event-time ATT estimate.

- se:

  Numeric; combined standard error.

- ci_low, ci_high:

  Numeric; lower and upper `1 - alpha` confidence-interval bounds
  following `ci_type` (defaulting to the fit's `ci_type`): the
  event-study-family simultaneous (family-wise) band under
  `"simultaneous"` (the default), or pointwise `1 - alpha` Wald bounds
  under `"pointwise"` (or when band construction degrades; see
  `attr(., "band_applied")` below). `NA` when `se` is `NA`, and
  `(estimate, estimate)` when `se` is `0`.

- p_value:

  Numeric; follows `ci_type` (defaulting to the fit's `ci_type`). Under
  `"pointwise"` (or when band construction degrades), the two-sided Wald
  p-value (`2 * pnorm(-|estimate / se|)`); under `"simultaneous"` (the
  default), the multiplicity-adjusted (family-wise) p-value matching the
  simultaneous band (#200). `NA` when `se` is `0` or `NA`.

The returned frame also carries the logical attribute
`attr(., "band_applied")` (#460), `TRUE` when its `ci_low` / `ci_high`
ARE the event-study-family simultaneous band and `FALSE` when they are
the pointwise Wald bounds — because the fit or the call asked for
pointwise intervals, because standard errors were unavailable on the
selected support, or because the band construction degraded. It is not
the same question as the fit's `ci_type`, which records what was
requested, nor as the fit's `catt_band_applied` slot, which answers it
for the cohort family: the two families are built from different
contrast matrices and fail independently, so one can be applied while
the other is not. **It is an attribute rather than a slot because no
slot could hold it.** This band is recomputed per call with that call's
arguments, so one fit answers differently for different calls: on a fit
carrying `catt_band_applied = TRUE`,
`attr(eventStudy(fit), "band_applied")` is `TRUE` while
`attr(eventStudy(fit, ci_type = "pointwise"), "band_applied")` is
`FALSE`. Like the slot, it records only that the band was applied:
`TRUE` does not imply the bounds are wider than the pointwise ones. Only
post-treatment event times (`e >= 0`) are included; pre-treatment
placebo periods would require an extended regression specification and
are out of scope for this initial release.

## Details

**High-dimensional (`p >= NT`) bands warn.** When the returned
`"simultaneous"` bounds are the `p >= NT` post-selection fallback rather
than a uniformly-valid band – which is every high-dimensional fit that
reaches the band at all, since this accessor always takes the analytic
route – the call emits a warning naming the remedy (#433). A
high-dimensional fit under `ci_type = "pointwise"`, or one whose
standard errors are unavailable, never builds a simultaneous band and so
does not warn. A \#308 coverage study measures the fallback band at
roughly 0.09 against 0.95 nominal, even when the selected support is
low-dimensional. The remedy is
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
with `family = "event_study"` and `method = "bootstrap"` on a
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
fit; no valid high-dimensional band exists for the other estimators.

The warning is the same classed condition
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
signals, `"fetwfe_highdim_postselection_band"`, so it can be caught or
muffled precisely:


    withCallingHandlers(
      eventStudy(fit),
      fetwfe_highdim_postselection_band = function(w) invokeRestart("muffleWarning")
    )

[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) call this
function internally and muffle that condition, so they do not repeat it
on every render; instead, on `p >= NT` fits with computed standard
errors (including `ci_type = "pointwise"` fits),
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) render a two-line
post-selection caveat under their CATT preview and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) renders the
same two-line caveat as its ggplot caption when intervals are drawn (see
[`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md)).

**Numerical-integration tolerance warnings.** Under
`ci_type = "simultaneous"`, if any checked `mvtnorm` integration for the
event-study band still misses tolerance (see "Numerical integration" in
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)),
`eventStudy()` signals a classed `"fetwfe_mvtnorm_tolerance"` warning.
That warning becomes an error under `options(warn = 2)` and is **not**
muffled by [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), or
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

## See also

[`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
for the parallel per-cohort accessor;
[`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
for the fully disaggregated per-(cohort, time) accessor.

## Examples

``` r
if (FALSE) { # \dontrun{
  coefs <- genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2)
  dat <- simulateData(coefs, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 123)
  res <- fetwfeWithSimulatedData(dat)
  eventStudy(res)
} # }
```
