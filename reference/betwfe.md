# Bridge-penalized extended two-way fixed effects

Implementation of extended two-way fixed effects with a bridge penalty.
Estimates overall ATT as well as CATT (cohort average treatment effects
on the treated units).

## Usage

``` r
betwfe(
  pdata,
  time_var,
  unit_var,
  treatment,
  response,
  covs = c(),
  indep_counts = NA,
  sig_eps_sq = NA,
  sig_eps_c_sq = NA,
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
  ci_type = c("simultaneous", "pointwise")
)
```

## Arguments

- pdata:

  Dataframe; the panel data set. Each row should represent an
  observation of a unit at a time. Should contain columns as described
  below.

- time_var:

  Character; the name of a single column containing a variable for the
  time period. This column is expected to contain integer values (for
  example, years). Recommended encodings for dates include format YYYY,
  YYYYMM, or YYYYMMDD, whichever is appropriate for your data. The
  sorted distinct values are the panel's periods, and event time, the
  number of periods since a cohort's adoption, counts steps along them
  whatever the coding: under YYYYMM, 199012 to 199101 is one period.

- unit_var:

  Character; the name of a single column containing a variable for each
  unit. This column is expected to contain character values (i.e. the
  "name" of each unit).

- treatment:

  Character; the name of a single column containing a variable for the
  treatment dummy indicator. This column is expected to contain integer
  values, and in particular, should equal 0 if the unit was untreated at
  that time and 1 otherwise. Treatment should be an absorbing state;
  that is, if unit `i` is treated at time `t`, then it must also be
  treated at all times `t` + 1, ..., `T`. Any units treated in the first
  time period will be removed automatically. Under the default
  `allow_no_never_treated = TRUE`, a panel with no never-treated units
  is truncated with a warning, provided at least one treated cohort and
  two periods remain; with `allow_no_never_treated = FALSE` it is an
  error.

- response:

  Character; the name of a single column containing the response for
  each unit at each time. The response must be an integer or numeric
  value.

- covs:

  (Optional.) Either a character vector containing the names of the
  columns for covariates (e.g., `covs = c("x1", "x2")`), or a one-sided
  formula (e.g., `covs = ~ x1 + x2`) – the formula form mirrors the
  convention used by `did::att_gt(xformla = ...)`. Only additive bare
  variable names are supported in the formula form; for derived
  variables, compute them in the data frame first and pass via the
  character-vector form. All of these columns are expected to contain
  integer, numeric, or factor values, and any categorical values will be
  automatically encoded as binary indicators. `covs` must not name the
  response, treatment, time, or unit column, and must not repeat a name.

  After units treated in the first period are dropped, each covariate is
  replaced by each retained unit's value in the first time period
  (later-period values are ignored). A covariate is dropped with a
  warning if any retained unit has a missing value in the first period,
  or if all retained units share the same first-period value. The fit
  stops with an error if a remaining covariate is infinite in the first
  period for any retained unit. For factor covariates, levels unused
  among retained units in the first period are dropped, the first
  remaining level (in [`levels()`](https://rdrr.io/r/base/levels.html)
  order) serves as the baseline, and each other remaining level becomes
  a binary indicator named `factor_level`. For
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  `betwfe()`, and rank-deficient `etwfe(add_ridge = TRUE)` fits,
  estimates depend on the baseline (set it with
  [`stats::relevel()`](https://rdrr.io/r/stats/relevel.html) for
  unordered factors, or via `levels` in
  [`factor()`](https://rdrr.io/r/base/factor.html)); unpenalized
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fits (`add_ridge = FALSE`) are invariant to baseline choice.

  In
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and `betwfe()`, the penalized cohort and time effects are those of a
  unit whose covariates are all zero. If zero is far from your data,
  subtract a fixed value first (for example, `1970` from a birth year);
  otherwise the estimates can be inaccurate and the fit slow.

  If no covariates are provided, the treatment effect estimation will
  proceed, but it will only be valid under unconditional versions of the
  parallel trends and no anticipation assumptions. Default is c().

- indep_counts:

  (Optional.) Integer; a vector of cohort counts from a sample
  independent of `pdata`: the number of units in the untreated cohort,
  then in each treated cohort in adoption order. When supplied, the
  cohort probabilities that weight the overall ATT and the
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  estimates come from these counts instead of from `pdata`. The counts
  describe the panel the estimator fits: units treated in the first
  period are dropped, and on a panel with no never-treated units the
  latest cohort becomes the untreated cohort (see
  `allow_no_never_treated`). So the length of `indep_counts` must equal
  1 plus the number of treated cohorts that remain, all entries must be
  strictly positive, and the counts must sum to the number of units that
  remain. It is not needed for an exact standard error: the default
  standard error is already asymptotically exact (see `se_type`).
  Default is NA (cohort probabilities come from `pdata`).

- sig_eps_sq:

  (Optional.) Numeric; the variance of the row-level IID noise assumed
  to apply to each observation. See Section 2 of Faletto (2025) for
  details. It is best to provide this variance and `sig_eps_c_sq` if
  both are known (for example, if you are using simulated data); if this
  variance is unknown, this argument can be omitted, and the variance
  will be estimated by REML on the linear mixed-effects model
  `y ~ X + (1 | unit)` via
  [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) (Bates et al.
  2015; Patterson & Thompson 1971). When both variances are supplied,
  `sig_eps_sq` also sets the scale of the bridge penalty's grid (the
  response is divided by `sqrt(sig_eps_sq)` before the fit), so a value
  supplied in the wrong units can move the estimates, not only their
  standard errors. Default is NA.

- sig_eps_c_sq:

  (Optional.) Numeric; the variance of the unit-level IID noise (random
  effects) assumed to apply to each observation. See Section 2 of
  Faletto (2025) for details. It is best to provide this variance and
  `sig_eps_sq` if both are known (for example, if you are using
  simulated data); if this variance is unknown, this argument can be
  omitted, and the variance will be estimated by REML via
  [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) on the linear
  mixed-effects model `y ~ X + (1 | unit)` (Bates et al. 2015; Patterson
  & Thompson 1971). Default is NA.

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
  regularization. `q` = 1 is the lasso, and for 0 \< `q` \< 1, it is
  possible to get standard errors and confidence intervals. Must be in
  `(0, 1]` (`q > 1` is not currently supported). Default is 0.5.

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

  Character; one of `"default"`, `"conservative"`, or `"cluster"`.
  `"default"` returns the tight Gaussian standard error
  `sqrt(att_var_1 + att_var_2 + att_var_3)` with the paper's differences
  matrix `D_N` the identity on every coefficient block, since `betwfe()`
  applies the bridge penalty to the coefficients themselves. The three
  terms come from the noise in the outcome, the estimated cohort
  weights, and the estimated covariate means of the cohorts (0 without
  covariates; see `att_se`). This is asymptotically exact for the
  weights that the package uses, the cohort sample proportions
  `hat_pi_g = N_g / N` (shown in a revision of Faletto (2025) in
  preparation; see
  [`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)).
  `"conservative"` returns the Cauchy-Schwarz upper bound
  `sqrt(att_var_1 + att_var_3) + sqrt(att_var_2)` (Theorems 6.4(c) and
  C.1(h) of Faletto (2025); arXiv v4 omits `att_var_3`). It is only
  needed for cohort weights whose errors may be correlated with the
  other two, for example weights that use outcome residuals, which the
  package does not currently implement. Supplying `indep_counts` makes
  `"conservative"` give the same standard error as `"default"` (Theorem
  6.4(b)). `"cluster"` is an *experimental* unit-clustered Liang-Zeger
  sandwich SE on the bridge-selected support (see the companion vignette
  `inference_vignette` for details). `"cluster"` is only meaningful when
  `q < 1` (the bridge oracle property is required), and the SE is `NA`
  regardless of `se_type` whenever `calc_ses` is `FALSE` (see `att_se`).
  The default `"default"` was the conservative Cauchy-Schwarz formula in
  versions \<= 1.11.7; v1.12.0 switched the default to the tight
  Gaussian variance. Default is `"default"`.

- lambda_selection:

  Character; method for selecting the penalty parameter `lambda`. Either
  `"cv"` (10-fold cross-validation via
  [`grpreg::cv.grpreg`](https://pbreheny.github.io/grpreg/reference/cv.grpreg.html)
  for `0 < q < 1`, or
  [`glmnet::cv.glmnet`](https://glmnet.stanford.edu/reference/cv.glmnet.html)
  for the `q = 1` lasso; the v1.13.0+ default) or `"bic"` (BIC over the
  solver's lambda grid; the prior default for v1.12.0 and earlier).
  `"cv"` is the default and recommended choice (on `betwfe()`, CV
  achieves higher CI coverage than BIC in moderate dimensions, and on
  [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  BIC keeps 7 features where CV keeps 16). The default switched in
  v1.13.0 after severe bias under the prior BIC default (#164), traced
  in moderate dimensions to a BIC scoring bug (#590). See
  `inference_vignette` ("Choosing the bridge penalty parameter") for
  details.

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
  internally to `as.integer(N * T)`. Ignored when
  `lambda_selection = "bic"`.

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
  multiplicity-adjusted p-value matching the band (Bonferroni under
  `se_type = "conservative"` without `indep_counts`), under
  `"pointwise"` the per-cohort Wald p-value (#200). The standard errors
  (`se`) and selection flags (`selected`) are the same under both
  settings, and the overall-ATT confidence interval (a single scalar) is
  unaffected. When standard errors are unavailable (`q = 1`, or a
  rank-deficient design) the bounds are `NA` under both settings.
  Default is `"simultaneous"`.

## Value

An object of class `betwfe` containing the following elements:

- att_hat:

  The estimated overall average treatment effect for a randomly selected
  treated unit.

- att_se:

  A standard error for the ATT (see `se_type`). Its term `att_var_3`
  accounts for the estimated covariate means of the cohorts: the
  regression centers the covariates at each cohort's sample means, so
  the estimated effects are averages over the sampled units, while the
  ATT is an average over the population. A cohort with a single unit
  contributes 0 to this term, because the spread of its covariates
  cannot be estimated. The intervals for the overall effect and for the
  cohorts can cover far too rarely even if `p < NT`, most of all in
  small samples, mainly because the penalty pulls the estimates toward
  zero and the standard errors do not count that bias. `NA` when
  standard errors were not computed (`calc_ses` is `FALSE`), for example
  when `q = 1`.

- att_p_value:

  A two-sided p-value for the overall ATT against the null
  `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
  `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out
  fallback).

- att_selected:

  Logical scalar; `TRUE` if `att_hat` is not exactly zero, `FALSE`
  otherwise. BETWFE uses bridge regression directly on the coefficients
  (rather than on the fused restrictions used by FETWFE); under the
  bridge oracle property of Kock (2013), `att_selected = FALSE` is an
  analogous asymptotic statement that the truth is zero under a sparsity
  assumption different from the one Theorem 6.2 establishes for FETWFE.

- catt_hats:

  A named vector containing the estimated average treatment effects for
  each cohort.

- catt_ses:

  A vector containing the (asymptotically exact, non-conservative)
  standard errors for the estimated average treatment effects within
  each cohort, named by cohort. `NA` when `calc_ses` is `FALSE`, for
  example when `q = 1`. The standard error of a cohort with a single
  unit leaves out the error in that cohort's average covariates, so it
  is too small if the effect varies with the covariates;
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) name such cohorts
  in a note.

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
  `p_value` is `NA`. The `catt_df` S3 class makes `[[` / `$` / `[`
  access on the pre-1.11.0 Title-Case column names (`Cohort`,
  `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`)
  [`stop()`](https://rdrr.io/r/base/stop.html) with a migration message
  pointing to the new name. See `NEWS.md` for the rename table.

- beta_hat:

  The full vector of estimated coefficients.

- treat_inds:

  The indices of `beta_hat` corresponding to the treatment effects for
  each cohort at each time.

- treat_int_inds:

  The indices of `beta_hat` corresponding to the interactions between
  the treatment effects for each cohort at each time and the covariates.

- sig_eps_sq:

  The provided `sig_eps_sq` if both variances were provided, and
  otherwise the REML estimate.

- sig_eps_c_sq:

  The provided `sig_eps_c_sq` if both variances were provided, and
  otherwise the REML estimate.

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

  The value of `lambda` chosen by the method recorded in
  `lambda_selection`. If this value is close to `lambda.min` or
  `lambda.max`, that could suggest that the range of `lambda` values
  should be expanded.

- lambda_star_model_size:

  The number of selected features (excluding the always-present
  intercept) in the chosen model. If this value is close to
  `lambda.max_model_size` or `lambda.min_model_size`, that could suggest
  that the range of `lambda` values should be expanded.

- lambda_selection:

  Character scalar; either `"cv"` or `"bic"`. Mirrors the
  `lambda_selection` argument the user passed.

- cv_folds:

  Integer scalar; the `cv_folds` value used when
  `lambda_selection = "cv"`, `NA_integer_` when
  `lambda_selection = "bic"`.

- cv_seed:

  Integer scalar; the seed actually fed to
  [`set.seed()`](https://rdrr.io/r/base/Random.html) to draw the
  cross-validation folds. Defaults to `as.integer(N * T)` when the user
  did not pass a seed. `NA_integer_` when `lambda_selection = "bic"`.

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

- X_ints:

  The design matrix created containing all interactions, time and cohort
  dummies, etc.

- y:

  The vector of responses, containing `nrow(X_ints)` entries.

- X_final:

  The GLS-whitened design matrix `X_ints`.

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

- y_mean:

  Numeric scalar; mean of the original (pre-centering) response. Stored
  so `augment()` can return fitted values on the original-response
  scale.

- response_col_name:

  Character scalar; the response column name in the original `pdata`.
  Consumed by
  [`augment.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.betwfe.md).

- time_var, unit_var, treatment:

  Character scalars; the corresponding arguments the user passed.
  Consumed by
  [`augment.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.betwfe.md)
  when auto-aligning a user-supplied panel to the fitted design.

- covs:

  Character vector; the original `covs` argument (before factor
  expansion).

- alpha:

  The alpha level used for confidence intervals.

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

  :   A list exposing the three variance pieces (`att_var_1`,
      `att_var_2`, `att_var_3`; see `att_se`) plus package-notation
      counterparts (`V_1`, `V_2`, `V_3`), the unit-scaled variance
      estimators (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`,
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

## References

Faletto, G (2025). Fused Extended Two-Way Fixed Effects for
Difference-in-Differences with Staggered Adoptions. *arXiv preprint
arXiv:2312.05985*. <https://arxiv.org/abs/2312.05985>.

Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting Linear
Mixed-Effects Models Using lme4. *Journal of Statistical Software*,
67(1), 1-48.
[doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01) .

Kock, A. B. (2013). Oracle Efficient Variable Selection in Random and
Fixed Effects Panel Data Models. *Econometric Theory*, 29(1), 115-152.

Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block
information when block sizes are unequal. *Biometrika*, 58(3), 545-554.

Pinheiro, J. C., & Bates, D. M. (2000). *Mixed-Effects Models in S and
S-PLUS*. Springer.

## Author

Gregory Faletto

## Examples

``` r
# `bacondecomp` (which supplies the `castle` data) and `lme4` (which the
# default fit uses to estimate the variance components) are Suggests-only
# dependencies, so guard the example on both.
if (requireNamespace("bacondecomp", quietly = TRUE) &&
    requireNamespace("lme4", quietly = TRUE)) {
  library(bacondecomp)

  data(castle)

  # Response: the log homicide rate. Treatment: `cdl` records the share of
  # the year the castle-doctrine law was in effect, so `cdl > 0` gives the
  # absorbing 0/1 treatment indicator.
  castle$l_homicide <- log(castle$homicide)
  castle$treated <- as.integer(castle$cdl > 0)

  # On this panel betwfe's bridge penalty selects every cohort out, so the
  # estimates and intervals below are all zero.
  res <- betwfe(
      pdata = castle,
      time_var = "year",
      unit_var = "state",
      treatment = "treated",
      response = "l_homicide",
      verbose = TRUE)

  # Average treatment effect on the treated units (x 100: log points,
  # approx. percent)
  print(100 * res$att_hat)

  # 95% confidence interval for ATT (x 100: log points, approx. percent)

  low_att <- 100 * (res$att_hat - qnorm(1 - 0.05 / 2) * res$att_se)
  high_att <- 100 * (res$att_hat + qnorm(1 - 0.05 / 2) * res$att_se)

  print(c(low_att, high_att))

  # Cohort average treatment effects and confidence intervals (x 100: log
  # points, approx. percent)

  catt_df_pct <- res$catt_df
  catt_df_pct[["estimate"]] <- 100 * catt_df_pct[["estimate"]]
  catt_df_pct[["se"]] <- 100 * catt_df_pct[["se"]]
  catt_df_pct[["ci_low"]] <- 100 * catt_df_pct[["ci_low"]]
  catt_df_pct[["ci_high"]] <- 100 * catt_df_pct[["ci_high"]]

  catt_df_pct
}
#> No covariates provided; skipping covariate processing.
#> Getting omega sqrt inverse estimate...
#> Done! Time to estimate noise variances:
#> 0.0555515289306641
#> Time to get sqrt inverse matrix:
#> 0.000399112701416016
#> Estimating bridge regression with 10-fold CV...
#> Done! Time for estimation:
#> 0.202948808670044
#> No treatment features selected; all treatment effects estimated to be 0.
#> [1] 0
#> [1] 0 0
#>   cohort estimate se ci_low ci_high p_value selected
#> 1   2005        0  0      0       0      NA    FALSE
#> 2   2006        0  0      0       0      NA    FALSE
#> 3   2007        0  0      0       0      NA    FALSE
#> 4   2008        0  0      0       0      NA    FALSE
#> 5   2009        0  0      0       0      NA    FALSE
```
