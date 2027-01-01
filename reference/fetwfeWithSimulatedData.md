# Run FETWFE on Simulated Data

This function runs the fused extended two-way fixed effects estimator
([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md))
on simulated data. It is simply a wrapper for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md):
it accepts an object of class `"FETWFE_simulated"` (produced by
[`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md))
and unpacks the necessary components to pass to
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).
So the outputs match
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
and the needed inputs match their counterparts in
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).

## Usage

``` r
fetwfeWithSimulatedData(
  simulated_obj,
  lambda.max = NA,
  lambda.min = NA,
  nlambda = 100,
  q = 0.5,
  verbose = FALSE,
  alpha = 0.05,
  add_ridge = FALSE,
  allow_no_never_treated = TRUE,
  se_type = "default",
  lambda_selection = "cv",
  cv_folds = 10L,
  cv_seed = NULL,
  ci_type = c("simultaneous", "pointwise"),
  fusion_structure = c("cohort", "event_study"),
  fusion_matrix = NULL,
  gls = TRUE
)
```

## Arguments

- simulated_obj:

  An object of class `"FETWFE_simulated"` containing the simulated panel
  data and design matrix.

- lambda.max:

  (Optional.) Positive finite numeric. Applies to both
  `lambda_selection = "cv"` and `lambda_selection = "bic"`. The largest
  `lambda` in the penalty grid will be `lambda.max`. If `NA`, one is
  selected automatically from the data. Ideally, the model at
  `lambda.max` selects close to 0 features, the model at `lambda.min`
  selects close to `p` features, and `nlambda` is large enough that
  models are considered across feasible sizes without making computation
  infeasible. You can manually adjust `lambda.max`, `lambda.min`, and
  `nlambda` if `lambda_star` sits at or near a grid endpoint, using
  `lambda.max_model_size`, `lambda.min_model_size`, and
  `lambda_star_model_size` to diagnose the grid. Default is `NA`.

- lambda.min:

  (Optional.) Numeric in `[0, 1)`. Applies to both
  `lambda_selection = "cv"` and `lambda_selection = "bic"`: the smallest
  penalty considered, expressed as a fraction of `lambda.max`
  (`lambda.min = 0` requires `nlambda >= 2`; for `0 < q < 1` and
  `nlambda >= 3`, `lambda.min = 0` places the penultimate penalty at
  `0.001 * lambda.max` and then jumps to `0`). When both `lambda.min`
  and `lambda.max` are `NA` on low-dimensional (`N * T > p`) panels, the
  default ratio is anchored to the noise scale and capped above at the
  solver baseline (`0.001` for `0 < q < 1`, `0.0001` for `q = 1`) and
  below at `1e-8`, so strong common trends do not cut off the grid
  before treatment effects enter; when noise-anchoring widens a
  `0 < q < 1` automatic grid, a short convergence trial tests two
  smaller warm-start penalties ahead of the returned grid (dropped prior
  to selection if they converge, with fallback to the widened grid
  without warm-start or the baseline ratio when the trial does not
  converge). On `N * T > p` panels, supplying `lambda.max` uses the
  `0.001` (`0 < q < 1`) or `0.0001` (`q = 1`) baseline ratio without
  automatic widening, and a warning is emitted whenever the selected
  `lambda_star` equals a positive smallest penalty on a multi-penalty
  grid. On high-dimensional (`N * T <= p`) panels, the baseline ratio
  (`0.05` for `0 < q < 1`, `0.01` for `q = 1`) is used without automatic
  widening or a boundary warning; if `N * T` is at or close to `p` on a
  strong-trend panel, pass explicit `lambda.min` and `nlambda`. See
  `lambda.max` for details. Default is `NA`.

- nlambda:

  (Optional.) Positive integer. Applies to both
  `lambda_selection = "cv"` and `lambda_selection = "bic"`: the total
  number of `lambda` penalties considered. When `nlambda` is left at
  `100` alongside `lambda.min = NA` and `lambda.max = NA` on a
  low-dimensional (`N * T > p`) panel where noise-anchoring widens the
  grid beyond the baseline ratio, the grid length increases
  proportionally with the log span up to `200` to keep log-spacing
  uniform; any non-100 `nlambda` is used verbatim. Default is `100`.

- q:

  (Optional.) Numeric; determines what `L_q` penalty is used for the
  fusion regularization. `q` = 1 is the lasso, and for 0 \< `q` \< 1, it
  is possible to get standard errors and confidence intervals. Must be
  in `(0, 1]` (Faletto 2025 defines `q` in `(0, 2]`, but `q > 1` is not
  currently supported). Default is 0.5.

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
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md);
  see its `se_type` entry. This wrapper passes the simulator's
  independent cohort counts (`simulated_obj$indep_counts`) to
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  so `"conservative"` gives the same `att_se` as `"default"`.

- lambda_selection:

  Character; method for selecting the penalty parameter `lambda`. Either
  `"cv"` (10-fold cross-validation via
  [`grpreg::cv.grpreg`](https://pbreheny.github.io/grpreg/reference/cv.grpreg.html)
  for `0 < q < 1`, or
  [`glmnet::cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  for the `q = 1` lasso; the v1.13.0+ default) or `"bic"` (BIC over the
  solver's lambda grid; the prior default for v1.12.0 and earlier).
  `"cv"` is the default and recommended choice; on the
  [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  application, BIC keeps 1 feature where CV keeps 18. The default
  switched in v1.13.0 after simulation studies found severe
  finite-sample bias under the prior BIC default (#164), which in
  moderate dimensions was later traced to an intercept-scaling bug in
  BIC scoring (fixed in \#590). See the inference vignette section
  "Choosing the bridge penalty parameter" for details.

- cv_folds:

  Integer; number of folds for the CV path. Ignored when
  `lambda_selection = "bic"`. Default is 10.

- cv_seed:

  Integer or `NULL`; the seed passed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) to draw the
  cross-validation folds. The folds are row-level: the draw is assigned
  to the rows unit by unit, with the units in an order computed from
  their data rather than from their IDs. So relabeling the units does
  not change which `lambda` cross-validation selects, except through
  REML's small dependence on unit order when the noise variances are
  estimated (#535). If supplied, must be within
  `+/- .Machine$integer.max`. If `NULL` (the default), the seed defaults
  internally to `as.integer(N * T)` so consecutive calls on the same
  dataset are reproducible without the user having to specify a seed.
  The seed actually used is stored on the returned object as `cv_seed`.
  Ignored when `lambda_selection = "bic"`.

- ci_type:

  Character; one of `"simultaneous"` (default) or `"pointwise"`.
  Controls the confidence-interval bounds reported for the
  cohort-specific ATTs (in `catt_df`) and the event-study effects (from
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  shown by `print` / `summary` / `plot`, and surfaced by
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html) on
  the fitted object and on the
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  /
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
  outputs). `"simultaneous"` reports parametric simultaneous
  (family-wise, uniform) bands computed via
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md):
  each family's band covers all of its effects jointly with probability
  `1 - alpha`, matching the default presentation of
  `did::aggte(cband = TRUE)`. `"pointwise"` reports per-effect Wald
  intervals (each covers its own effect with probability `1 - alpha`, no
  joint guarantee — the behavior of versions \<= 1.15.1). Both the
  interval bounds and the per-cohort p-values (`p_value`) follow
  `ci_type`: under `"simultaneous"` the `p_value` is the single-step
  multiplicity-adjusted p-value matching the band (this wrapper passes
  `indep_counts`, so `"conservative"` gives the same p-values as
  `"default"`), under `"pointwise"` the per-cohort Wald p-value (#200).
  The standard errors (`se`) and selection flags (`selected`) are the
  same under both settings, and the overall-ATT confidence interval (a
  single scalar) is unaffected. When standard errors are unavailable
  (`calc_ses` is `FALSE`; for example `q = 1`, `gls = FALSE`, or a
  rank-deficient design) the bounds are `NA` under both settings.
  Default is `"simultaneous"`.

- fusion_structure:

  Character; one of `"cohort"` or `"event_study"`. `"cohort"` (the
  default) uses the within-cohort / between-cohort two-way fusion
  penalty. `"event_study"` instead fuses treatment effects at the same
  time since treatment (event time `e = t - g`) across cohorts. The
  event-study penalty carries the same theoretical guarantees as the
  default (Faletto 2025); the same fusion structure applies to the base
  treatment-effect block and, when `d > 0`, to each
  covariate-by-treatment interaction block (the fixed-effect blocks are
  unchanged).

- fusion_matrix:

  (Optional.) Numeric matrix or `NULL` (the default). An advanced-use
  override: a user-supplied `num_treats x num_treats` forward
  differences matrix `D_N` for the treatment-effect block, encoding an
  arbitrary fusion structure beyond the two built-ins. When non-`NULL`
  it overrides `fusion_structure` for the base treatment-effect block
  and, when `d > 0`, for all `d` covariate-by-treatment interaction
  blocks (the fixed-effect blocks are unchanged); the estimator uses
  `solve(fusion_matrix)` internally. The rows/columns are interpreted in
  the cohort-major `(g, t)` order used internally for the treatment
  effects: row/column `i` corresponds to base treatment effect `i`, with
  the cohorts in adoption order and each cohort's effects in event-time
  order. A cohort first treated at position `k` among the `T` periods
  has `T - k + 1` effects, and `num_treats` is their total over the
  treated cohorts; when the cohorts adopt in consecutive periods
  `2, ..., G + 1`, it equals `T * G - G * (G + 1) / 2`. The periods and
  cohorts are those of the panel
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits (see the `treatment` and `allow_no_never_treated` entries of
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)),
  and `length(fit$treat_inds)` from a fit on the same data gives
  `num_treats`. `fusion_matrix` must be a finite, invertible numeric
  matrix of that exact dimension (otherwise
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  stops). Under the paper's fixed-dimension scoping, *any* finite
  invertible `D_N` of that dimension inherits the paper's inferential
  guarantees: the theory depends on `D_N` only through its invertibility
  and singular-value bounds, which a fixed invertible matrix
  automatically satisfies, and swapping in a different `D_N` from this
  class changes only constant factors. A numerically near-singular
  (ill-conditioned) `D_N` still yields a valid point estimator but emits
  a [`warning()`](https://rdrr.io/r/base/warning.html) that its inverse
  may be unreliable. Default is `NULL` (use the built-in
  `fusion_structure`).

- gls:

  (Optional.) Logical; default `TRUE`. When `TRUE`, the design is
  GLS-whitened using REML-estimated (or supplied) variance components —
  the standard, efficient path. When `FALSE`,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  **skips GLS whitening and variance-component estimation entirely**,
  fitting on the un-whitened (fusion-transformed) design. This is the
  high-dimensional (`p >= NT`) path: REML cannot estimate the variance
  components there (the `p < N(T - 1)` REML guard would otherwise stop
  the fit). A `gls = FALSE` fit has `calc_ses = FALSE` (no
  within-selection oracle standard errors) and un-whitened
  `internal$X_final` / `internal$y_final`. It gives point estimates;
  when `p >= NT`,
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  with `method = "bootstrap"` also gives it cluster-robust simultaneous
  confidence bands, and when `p < NT` it has no standard errors.
  `add_ridge = TRUE` is not supported, and supplied `sig_eps_sq` /
  `sig_eps_c_sq` are ignored, under `gls = FALSE`. A `gls = FALSE` fit
  is not standardized by a noise-variance estimate, so its estimates
  depend on the units of the response (#490).

## Value

An object of class `fetwfe` containing the following elements:

- att_hat:

  The estimated overall average treatment effect for a randomly selected
  treated unit.

- att_se:

  A standard error for the ATT (see `se_type`). `NA` when standard
  errors were not computed (`calc_ses` is `FALSE`), for example when
  `q = 1` or `gls = FALSE`.

- att_p_value:

  A two-sided p-value for the overall ATT against the null
  `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
  `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out
  fallback). See the package vignette section "Testing the zero-effect
  null" for interpretation guidance under selection consistency.

- att_selected:

  Logical scalar; `TRUE` if `att_hat` is not exactly zero (i.e., at
  least one cohort's bridge-penalized coefficient survived selection),
  `FALSE` otherwise. Under FETWFE Theorem 6.2 (restriction selection
  consistency), `att_selected = FALSE` is the asymptotic statement that
  the truth is zero.

- catt_hats:

  A named vector containing the estimated average treatment effects for
  each cohort.

- catt_ses:

  A vector containing the (asymptotically exact, non-conservative)
  standard errors for the estimated average treatment effects within
  each cohort, named by cohort. `NA` when `calc_ses` is `FALSE`, for
  example when `q = 1` or `gls = FALSE`. The standard error of a cohort
  with a single unit leaves out the error in that cohort's average
  covariates, so it is too small if the effect varies with the
  covariates; [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) name such cohorts
  in a note. The cohorts' intervals can cover far too rarely even if
  `p < NT`, most of all in small samples, mainly because the penalty
  pulls the cohorts' effects toward each other and the standard errors
  do not count that bias.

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
  (`ci_low`, `ci_high`), per-cohort p-values (`p_value`), and a
  `selected` logical flag (`TRUE` when the bridge penalty left the
  cohort's CATT nonzero). For selected-out cohorts (`selected = FALSE`),
  `p_value` is `NA` — the inferential content lives in `selected`. The
  `catt_df` S3 class makes `[[` / `$` / `[` access on the pre-1.11.0
  Title-Case column names (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`,
  `ConfIntHigh`, `P_value`) [`stop()`](https://rdrr.io/r/base/stop.html)
  with a migration message pointing to the new name. See `NEWS.md` for
  the rename table.

- beta_hat:

  The full vector of estimated coefficients.

- treat_inds:

  The indices of `beta_hat` corresponding to the treatment effects for
  each cohort at each time.

- treat_int_inds:

  The indices of `beta_hat` corresponding to the interactions between
  the treatment effects for each cohort at each time and the covariates.

- sig_eps_sq:

  When `gls` is `TRUE`, the provided `sig_eps_sq` if both variances were
  provided, and otherwise the REML estimate; `NA` when `gls` is `FALSE`.

- sig_eps_c_sq:

  When `gls` is `TRUE`, the provided `sig_eps_c_sq` if both variances
  were provided, and otherwise the REML estimate; `NA` when `gls` is
  `FALSE`.

- lambda.max:

  The largest `lambda` of the grid used (in response units), equal to a
  supplied `lambda.max` when provided.

- lambda.max_model_size:

  The number of selected features (excluding the always-present
  intercept) at `lambda.max`. As mentioned above, ideally this value is
  close to 0.

- lambda.min:

  The smallest `lambda` of the grid used (in response units), reflecting
  a supplied `lambda.min` ratio scaled by `lambda.max` when provided (or
  equal to `lambda.max` when `nlambda = 1`).

- lambda.min_model_size:

  The number of selected features (excluding the always-present
  intercept) at `lambda.min`. As mentioned above, ideally this value is
  close to `p` (under `q = 1`, lasso paths allow coefficient dropout and
  re-entry, so intermediate penalties can select more features than
  `lambda.min`).

- lambda_star:

  The value of `lambda` chosen by the selection method recorded in
  `lambda_selection`. If this value is close to `lambda.min` or
  `lambda.max`, that could suggest that the range of `lambda` values
  should be expanded.

- lambda_star_model_size:

  The number of selected features (excluding the always-present
  intercept) in the chosen model. If this value is close to
  `lambda.max_model_size` or `lambda.min_model_size`, that could suggest
  that the range of `lambda` values should be expanded.

- lambda_selection:

  Character scalar; either `"cv"` (cross-validation via
  [`grpreg::cv.grpreg`](https://pbreheny.github.io/grpreg/reference/cv.grpreg.html)
  for `0 < q < 1` or
  [`glmnet::cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  for `q = 1`; v1.13.0+ default) or `"bic"` (BIC over the solver's
  lambda grid; the prior default). Mirrors the `lambda_selection`
  argument the user passed.

- cv_folds:

  Integer scalar; the `cv_folds` value used when
  `lambda_selection = "cv"`, `NA_integer_` when
  `lambda_selection = "bic"`.

- cv_seed:

  Integer scalar; the seed actually fed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) to draw the
  cross-validation folds. Defaults to `as.integer(N * T)` when the user
  did not pass a seed. `NA_integer_` when `lambda_selection = "bic"`.

- fusion_structure:

  Character scalar; the `fusion_structure` argument the user passed
  (`"cohort"` or `"event_study"`), recording which fusion-penalty
  differences matrix was used for the treatment effects.

- fusion_matrix:

  The user-supplied custom forward differences matrix `D_N` (a
  `num_treats x num_treats` numeric matrix), or `NULL` if none was
  supplied. When non-`NULL` it overrode `fusion_structure` for the base
  treatment-effect block and, when `d > 0`, for all `d`
  covariate-by-treatment interaction blocks (the fixed-effect blocks are
  unchanged); the estimator used `solve(fusion_matrix)` internally. See
  the `fusion_matrix` argument.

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

- alpha:

  The alpha level used for confidence intervals.

- calc_ses:

  Logical indicating whether standard errors were calculated. Same as
  `$internal$calc_ses`; duplicated at top level for parity with
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (#180).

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

- ci_type:

  Character scalar; the `ci_type` argument the user passed
  (`"simultaneous"` or `"pointwise"`), controlling whether the reported
  `catt_df` /
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  confidence-interval bounds are simultaneous (family-wise) or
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

  Numeric scalar; the mean of the original (pre-centering) response.
  Stored so `augment()` can return fitted values on the
  original-response scale.

- response_col_name:

  Character scalar; the name of the response column in the original
  `pdata`. Consumed by `augment.<class>()`.

- time_var, unit_var, treatment:

  Character scalars; the `time_var` / `unit_var` / `treatment` arguments
  the user passed. Consumed by `augment.<class>()` when auto-aligning a
  user-supplied panel to the fitted design (e.g., dropping
  first-period-treated units the estimator removed internally, and
  sorting rows to match the design matrix's internal `(unit, time)`
  order).

- covs:

  Character vector; the original `covs` argument the user passed (before
  any factor expansion the estimator performed internally).

- internal:

  A list containing internal outputs that are typically not needed for
  interpretation:

  X_ints

  :   The design matrix created containing all interactions, time and
      cohort dummies, etc.

  y

  :   The vector of responses, containing `nrow(X_ints)` entries.

  X_final

  :   The design matrix after applying the change in coordinates to fit
      the model, GLS-whitened when `gls` is `TRUE` (see `gls`).

  y_final

  :   The final response, GLS-whitened when `gls` is `TRUE` (see `gls`),
      with `p` zeros appended for the ridge penalty when `add_ridge` is
      `TRUE`.

  theta_hat

  :   The vector of estimated coefficients in the transformed (fused)
      space, including the intercept as the first element.

  calc_ses

  :   Logical indicating whether standard errors were calculated.

  variance_components

  :   A list exposing the three variance pieces (`att_var_1`,
      `att_var_2`, `att_var_3`) plus their package-notation counterparts
      (`V_1`, `V_2`, `V_3`), the unit-scaled variance estimators
      (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`,
      `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled
      `hat_v_N = T * tilde_v_N`. The Wald CI is
      `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]`
      (equivalently `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto
      2025). New in v1.12.0 (issue \#141 + \#146).

  first_year

  :   Integer or numeric scalar; the first (earliest) `time_var` value
      in the panel after `idCohorts()` processing. Consumed by
      [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
      to map `cohort_probs`' cohort labels (treatment-start years) to
      1-based panel-time-index offsets when the labels are
      integer-coercible. New in v1.13.3 (issue \#174).

  d_inv_treat

  :   The inverted custom treatment-effect fusion block
      `solve(fusion_matrix)` (a `num_treats x num_treats` numeric
      matrix), or `NULL` if no `fusion_matrix` was supplied. Consumed by
      [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
      and
      [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
      so the access-time bands reuse the same fusion block the fit used
      (#236).

The object has methods for
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`coef()`](https://rdrr.io/r/stats/coef.html). By default,
[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) only show the
essential outputs. To see internal details, use
`print(x, show_internal = TRUE)` or `summary(x, show_internal = TRUE)`.
The [`coef()`](https://rdrr.io/r/stats/coef.html) method returns the
vector of estimated coefficients (`beta_hat`).

## Examples

``` r
if (FALSE) { # \dontrun{
  # Generate coefficients
  coefs <- genCoefs(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2, seed = 123)

  # Simulate data using the coefficients
  sim_data <- simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)

  result <- fetwfeWithSimulatedData(sim_data)
} # }
```
