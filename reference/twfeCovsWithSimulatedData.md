# Run twfeCovs on Simulated Data

This function runs the two-way fixed effects estimator with covariates,
fit by least squares
([`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)),
on simulated data. It is simply a wrapper for
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md):
it accepts an object of class `"FETWFE_simulated"` (produced by
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md))
and unpacks the necessary components to pass to
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).
So the outputs match
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
and the needed inputs match their counterparts in
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).

## Usage

``` r
twfeCovsWithSimulatedData(
  simulated_obj,
  verbose = FALSE,
  alpha = 0.05,
  add_ridge = FALSE,
  allow_no_never_treated = TRUE,
  se_type = "default",
  ci_type = c("simultaneous", "pointwise")
)
```

## Arguments

- simulated_obj:

  An object of class `"FETWFE_simulated"` containing the simulated panel
  data and design matrix.

- verbose:

  Logical; if TRUE, more details on the progress of the function will be
  printed as the function executes. Default is FALSE.

- alpha:

  Numeric; function will calculate (1 - `alpha`) confidence intervals
  for the cohort average treatment effects that will be returned in
  `catt_df`.

- add_ridge:

  (Optional.) Logical; if TRUE, adds a small amount of ridge
  regularization to the (untransformed) coefficients to stabilize
  estimation. Default is FALSE.

- allow_no_never_treated:

  (Optional.) Logical; if `TRUE` (default) and the input panel contains
  no never-treated units, the panel is auto-truncated by dropping time
  periods at and after the latest cohort's start time — the units in
  that latest cohort then serve as the never-treated comparison group in
  the retained sub-panel — with a warning naming the dropped periods. If
  `FALSE`, the estimator stops with an error in this case (the package's
  behavior prior to version 1.5.6). The argument has no effect when the
  input already contains never-treated units. Default is `TRUE`.

- se_type:

  Character; one of `"default"`, `"conservative"`, or `"cluster"`, as in
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md);
  see its `se_type` entry. This wrapper passes the simulator's
  independent cohort counts (`simulated_obj$indep_counts`) to
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  so `"conservative"` gives the same `att_se` as `"default"`. Default is
  `"default"`.

- ci_type:

  Character; one of `"simultaneous"` (default) or `"pointwise"`.
  Controls the confidence-interval bounds reported for the
  cohort-specific ATTs (in `catt_df`). `"simultaneous"` reports
  parametric simultaneous (family-wise, uniform) bands computed via
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md):
  the band covers all cohort effects jointly with probability
  `1 - alpha`, matching the default presentation of
  `did::aggte(cband = TRUE)`. `"pointwise"` reports per-effect Wald
  intervals (each covers its own effect with probability `1 - alpha`, no
  joint guarantee — the behavior of versions \<= 1.15.1). Both the
  interval bounds and the per-cohort p-values (`p_value`) follow
  `ci_type` (single-step multiplicity-adjusted under `"simultaneous"` —
  this wrapper passes `indep_counts`, so `"conservative"` gives the same
  p-values as `"default"` — and per-cohort Wald under `"pointwise"`;
  \#200); the standard errors (`se`) are the same under both settings.
  `twfeCovs` estimates a single pooled effect per cohort, so only the
  cohort family is affected (it has no event-study surface). When
  standard errors are unavailable (e.g., a rank-deficient design) the
  bounds are `NA` under both settings. Default is `"simultaneous"`.

## Value

An object of class `twfeCovs` containing the following elements:

- att_hat:

  The estimated overall average treatment effect for a randomly selected
  treated unit.

- att_se:

  A standard error for the ATT (see `se_type`). If the Gram matrix is
  not invertible, this will be NA.

- att_p_value:

  A two-sided p-value for the overall ATT against the null
  `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
  `att_se` is zero or `NA`. Standard post-OLS interpretation; `twfeCovs`
  does not perform selection.

- catt_hats:

  A named vector containing the estimated average treatment effects for
  each cohort.

- catt_ses:

  A vector containing the (asymptotically exact, non-conservative)
  standard errors for the estimated average treatment effects within
  each cohort, named by cohort. If the Gram matrix is not invertible,
  the entries are NA.

- cohort_probs:

  A vector of the estimated probabilities of being in each cohort
  conditional on being treated, which was used in calculating `att_hat`.
  If `indep_counts` was provided, `cohort_probs` was calculated from
  that; otherwise, it was calculated from the counts of units in each
  treated cohort in `pdata`.

- catt_df:

  A data frame (with S3 class `c("catt_df", "data.frame")`) displaying
  the cohort names (`cohort`), average treatment effects (`estimate`),
  standard errors (`se`), `1 - alpha` confidence interval bounds
  (`ci_low`, `ci_high`), and per-cohort p-values (`p_value`). No
  `selected` column; `twfeCovs` does not perform selection. The
  `catt_df` S3 class makes `[[` / `$` / `[` access on the pre-1.11.0
  Title-Case column names (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`,
  `ConfIntHigh`, `P_value`) [`stop()`](https://rdrr.io/r/base/stop.html)
  with a migration message pointing to the new name. See `NEWS.md` for
  the rename table.

- beta_hat:

  The full vector of estimated coefficients.

- treat_inds:

  The indices of `beta_hat` corresponding to the treatment effects for
  each cohort.

- treat_int_inds:

  Always `NULL` for
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  which fits one pooled effect per cohort with no covariate-by-treatment
  interactions (retained as a slot for parity with the sibling estimator
  classes).

- sig_eps_sq:

  The provided `sig_eps_sq` if both variances were provided, and
  otherwise the REML estimate.

- sig_eps_c_sq:

  The provided `sig_eps_c_sq` if both variances were provided, and
  otherwise the REML estimate.

- X_ints:

  The design matrix created containing all interactions, time and cohort
  dummies, etc.

- y:

  The vector of responses, containing `nrow(X_ints)` entries.

- X_final:

  The GLS-whitened design matrix of
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)'s
  model, which has one treatment column per cohort.

- y_final:

  The GLS-whitened response `y`, with `p` zeros appended for the ridge
  penalty when `add_ridge` is `TRUE`.

- N:

  The final number of units that were in the data set used for
  estimation (after any units may have been removed because they were
  treated in the first time period).

- T:

  The number of time periods in the final data set.

- G:

  The final number of treated cohorts that appear in the final data set.

- R:

  Deprecated alias for `G`, retained for backward compatibility;
  populated with the same value. Use `G`. Will be removed in a future
  release.

- d:

  The final number of covariate columns used in estimation, counting
  expanded factor indicators (for example, a numeric covariate plus a
  three-level factor contributes `d = 3`), after dropping any covariate
  column that has a missing value in the first time period for at least
  one retained unit or takes the same first-period value for every
  retained unit.

- p:

  The final number of columns in the full set of covariates used to
  estimate the model.

- calc_ses:

  Logical indicating whether standard errors were calculated.

- cohort_probs_overall:

  A vector of the estimated cohort probabilities on the overall sample
  (treated and untreated), used in computing the variance of the overall
  ATT.

- indep_counts_used:

  Logical scalar; `TRUE` if a valid `indep_counts` argument was
  provided, so the cohort probabilities came from it, and `FALSE`
  otherwise.

- se_type:

  Character scalar; the `se_type` argument the user passed (`"default"`,
  `"conservative"`, or `"cluster"`).

- alpha:

  The alpha level used for confidence intervals.

- ci_type:

  Character scalar; the `ci_type` argument the user passed
  (`"simultaneous"` or `"pointwise"`), controlling whether the reported
  `catt_df` confidence-interval bounds are simultaneous (family-wise) or
  pointwise.

- catt_band_applied:

  Logical scalar; `TRUE` when the fit-time cohort-family simultaneous
  band was computed and written into `catt_df`, and `FALSE` otherwise —
  including when `ci_type = "pointwise"`, when standard errors were
  unavailable, and when the band construction degraded. It records only
  whether the band was applied: it does not imply the band is wider than
  the pointwise interval (they coincide when fewer than two effects have
  positive variance) and does not imply the band is informative (a
  degenerate fit can carry an all-zero band with `TRUE`).

- y_mean:

  Numeric scalar; mean of the original (pre-centering) response,
  retained for slot parity with the sibling estimator classes
  (`augment()` is intentionally not defined for `twfeCovs` objects).

- response_col_name:

  Character scalar; the response column name in the original `pdata`,
  retained for slot parity with the sibling estimator classes
  (`augment()` is intentionally not defined for `twfeCovs` objects and
  raises an error).

- time_var, unit_var, treatment:

  Character scalars; the corresponding arguments the user passed.

- covs:

  Character vector; the original `covs` argument (before factor
  expansion).

- internal:

  A list containing internal outputs that are typically not needed for
  interpretation, packaged here for parity with
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  so downstream consumers can use a single canonical access path across
  all four estimator classes (#144). The first five sub-slots (`X_ints`,
  `y`, `X_final`, `y_final`, `calc_ses`) are also duplicated at top
  level for backward compat; `variance_components` and `first_year` live
  only under `$internal`:

  X_ints

  :   The design matrix containing all interactions, time and cohort
      dummies, etc. Same value as top-level `X_ints`.

  y

  :   The vector of responses. Same as top-level `y`.

  X_final

  :   Same as top-level `X_final`.

  y_final

  :   The transformed response vector. Same as top-level `y_final`.

  calc_ses

  :   Logical indicating whether standard errors were calculated. Same
      as top-level `calc_ses`.

  variance_components

  :   A list exposing the variance pieces (`att_var_1`, `att_var_2`, and
      `att_var_3`, which is 0 because the model has no interactions
      between treatment and covariates) plus package-notation
      counterparts (`V_1`, `V_2`, `V_3`), the unit-scaled variance
      estimators (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`,
      `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled
      `hat_v_N = T * tilde_v_N`. The Wald CI is
      `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]`
      (equivalently `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto
      2025). New in v1.12.0 (issue \#141 + \#146).

  first_year

  :   Integer or numeric scalar; the first (earliest) `time_var` value
      in the panel after `idCohorts()` processing. Read by
      [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
      to map cohort labels to panel-time offsets
      ([`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
      does not accept `twfeCovs` objects).

The returned object is an S3-classed `"twfeCovs"` list with
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html),
[`coef()`](https://rdrr.io/r/stats/coef.html),
[`tidy()`](https://generics.r-lib.org/reference/tidy.html),
[`glance()`](https://generics.r-lib.org/reference/glance.html), and
[`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
methods, matching the three sibling estimators.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) is
intentionally not defined —
[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
estimates one pooled effect per cohort, so there is no per-(cohort,
time) / event-study structure to plot. `augment()` is intentionally not
defined — the coefficient vector lives in a reduced cohort-level basis
that `augment()`'s fitted-value path does not match. Both raise an
informative error (#58).

## Examples

``` r
if (FALSE) { # \dontrun{
  # Generate coefficients
  coefs <- genCoefs(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2, seed = 123)

  # Simulate data using the coefficients
  sim_data <- simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)

  result <- twfeCovsWithSimulatedData(sim_data)
} # }
```
