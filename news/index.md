# Changelog

## Version 1.57.0.9000

### Breaking changes

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (and their `*WithSimulatedData()` wrappers) now validate `lambda.min`
  as a ratio in `[0, 1)` for every `q` in `(0, 1]` (rejecting
  `lambda.min >= 1` for `q < 1` and accepting valid pairs with
  `lambda.max <= lambda.min < 1`), reject non-finite `lambda.max`,
  `NULL`, length-0, non-numeric, `NaN`, or multi-element all-`NA`
  `lambda.max`/`lambda.min`, invalid `nlambda`, and `nlambda = 1` paired
  with `lambda.min = 0`
  ([\#491](https://github.com/gregfaletto/fetwfePackage/issues/491),
  [\#701](https://github.com/gregfaletto/fetwfePackage/issues/701)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  and
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  now stop with a named error when a model-based variance is below `-1`,
  including in calls that used to return `NaN` standard errors.
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) can stop the
  same way, because they compute the event study
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now reject with a named error a response that is constant in the data
  or in the rows used for estimation, and stop when the estimated
  `sig_eps_sq` is 0, for example because the response varies only by
  period. Most such calls already failed with unrelated errors;
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  with supplied variances used to return estimates of zero for a
  constant response
  ([\#607](https://github.com/gregfaletto/fetwfePackage/issues/607)).

### Defensive improvements

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now stop with an error that names the column when the response
  contains `Inf` or `-Inf`, or when a covariate used in the fit is
  infinite in the first period for any retained unit. Most of these
  calls already failed, often with errors that named neither the column
  nor the cause. An infinite response in a unit or period that is
  dropped before estimation used to be ignored and now stops too, as a
  missing one already did
  ([\#602](https://github.com/gregfaletto/fetwfePackage/issues/602)).

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md),
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now reject fractional `T`, `G`, `d`, and `N` with a clear error
  instead of failing later with an unclear one.
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now also gives a clear error when `T`, `G`, `d`, `N`, `sig_eps_sq`, or
  `sig_eps_c_sq` is missing, infinite, or not numeric
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now require `guarantee_rank_condition` to be `TRUE` or `FALSE`, and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  requires the same of `gen_ints`; values such as `1`, `0`, and `"TRUE"`
  used to be accepted
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md),
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  now reject non-finite or missing scalar arguments (`T`, `G`, `d`,
  `eff_size`, `assignment_strength`, `assignment_interaction_strength`,
  `N`, `sig_eps_sq`, and `sig_eps_c_sq`) and out-of-range
  `n_signal_cohorts` at entry with named errors instead of silently
  accepting infinite assignment strengths or failing downstream
  ([\#454](https://github.com/gregfaletto/fetwfePackage/issues/454),
  [\#464](https://github.com/gregfaletto/fetwfePackage/issues/464),
  [\#550](https://github.com/gregfaletto/fetwfePackage/issues/550),
  [\#612](https://github.com/gregfaletto/fetwfePackage/issues/612)).

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now rejects `riesz_tol = Inf` as well as `riesz_max_iter` values that
  are `Inf`, non-integer, or above `.Machine$integer.max` (preserving
  `cv_time_budget = Inf`)
  ([\#614](https://github.com/gregfaletto/fetwfePackage/issues/614),
  [\#612](https://github.com/gregfaletto/fetwfePackage/issues/612)).
  Previously, on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits with `p >= NT` under `method = "bootstrap"`,
  `riesz_max_iter = Inf` threw a base-R
  [`seq_len()`](https://rdrr.io/r/base/seq.html) error and finite values
  `>= .Machine$integer.max + 1` (`2147483648`, integer or fractional)
  under `lambda_c = "cv"` triggered an
  [`as.integer()`](https://rdrr.io/r/base/integer.html) coercion warning
  before failing; calls on
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits or with `p < NT` or `method = "analytic"`, as well as
  `riesz_tol = Inf`, non-integer
  `riesz_max_iter < .Machine$integer.max + 1` (such as `1.5` or
  `2147483647.5`) under fixed `lambda_c` or `lambda_c = "cv"`, and
  fixed-`lambda_c` finite `riesz_max_iter > .Machine$integer.max`,
  previously returned results without erroring.

- [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md),
  [`tidy.cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortStudy.md),
  and
  [`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
  now validate `conf.int` as a single non-`NA` logical (`TRUE` or
  `FALSE`) and raise a named error on invalid inputs
  ([\#614](https://github.com/gregfaletto/fetwfePackage/issues/614)).
  Previously,
  [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md)
  coerced values such as `1`, `0`, `1L`, `"TRUE"`, `"F"`, and
  `factor("TRUE")` in `if (conf.int)` (and raised base-R condition
  errors on `NA`, `"yes"`, or length \> 1), while
  [`tidy.cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortStudy.md)
  and
  [`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
  silently swallowed any `conf.int` value via `...`.

- [`tidy()`](https://generics.r-lib.org/reference/tidy.html) on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fits and on
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  output now requires `conf.int` to be `TRUE` or `FALSE`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  fits requires the same of `conf_int`.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) used to
  accept values such as `1` and `"TRUE"`, and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) used to leave
  out the error bars without a message
  ([\#669](https://github.com/gregfaletto/fetwfePackage/issues/669)).

- The documentation of
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now says that `beta` needs the full-interaction length whether
  `gen_ints` is `TRUE` or `FALSE`; `gen_ints` only changes the returned
  `X` and its number of columns `p`. The `beta` length error no longer
  says `For gen_ints = TRUE`
  ([\#611](https://github.com/gregfaletto/fetwfePackage/issues/611)).

### Bug fixes

- The standard errors, confidence intervals, and p-values of
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now include the sampling error in each cohort’s average covariates, at
  which these functions center the treatment interactions. They used to
  leave it out, so the intervals covered the average treatment effects
  in the population too rarely whenever those effects vary with the
  covariates, no matter how many units the panel had. Standard errors
  never get smaller and can become several times larger when treatment
  effects vary strongly with the covariates, so anyone who reported
  results from a fit with covariates should refit. Estimates do not
  change, and neither do results without covariates or from
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).
  A cohort with a single unit adds nothing to this term, because its
  error cannot be estimated;
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) name such cohorts
  in a note. The term for the overall effect is `att_var_3` in
  `internal$variance_components`. Fits saved by earlier versions keep
  their old standard errors for the overall and cohort effects, while
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  compute new ones from them, so
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) now note
  earlier-version fits and advise refitting rather than reloading
  ([\#719](https://github.com/gregfaletto/fetwfePackage/issues/719)).

- [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now center the covariates in the treatment interactions at each
  cohort’s population mean instead of its sample mean, so the average
  treatment effects in the population are the ones that
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  returns. With covariates, a given `seed` now gives different responses
  ([\#719](https://github.com/gregfaletto/fetwfePackage/issues/719)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now return the same standard errors when a covariate is multiplied by
  a constant. With a covariate in very large or very small units, such
  as population in persons, they used to warn that the Gram matrix is
  not invertible and return `NA` standard errors, and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  returned `NA`s or stopped.
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  did the same for a covariate with a high level and a small spread,
  such as a year between 1999 and 2001, and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  did at far higher levels. Refit to get the missing standard errors.
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  still returns `NA` or stops when the level is about a million times
  the spread or more. A fit with exactly or almost exactly collinear
  covariates can gain or lose its standard errors. Bootstrap bands for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits with at least as many design columns as observations (`p >= NT`)
  still depend on the units
  ([\#713](https://github.com/gregfaletto/fetwfePackage/issues/713)).

- The clustered standard errors of
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and the bootstrap bands that
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  computes for their fits, are no longer wrong when the spread of a
  covariate is less than about a ten-millionth of its level. The
  covariate used to be left out of the regression behind them, without a
  warning. Refit to correct stored standard errors. The default standard
  errors can still be too large for such a covariate if the variance
  components are estimated, because
  [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) has the same
  problem. Subtracting a constant from the covariate avoids this
  ([\#713](https://github.com/gregfaletto/fetwfePackage/issues/713)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (and their `*WithSimulatedData()` wrappers) now honor `lambda.max`,
  `lambda.min`, and `nlambda` under `lambda_selection = "cv"` (in
  addition to `"bic"`), anchor the default `lambda.min` ratio and
  log-scaled `nlambda` to the noise scale on low-dimensional
  (`N * T > p`) panels when `lambda.min` and `lambda.max` are `NA`
  (using a short convergence trial on widened `0 < q < 1` paths to
  warm-start with two smaller penalties when they converge, and falling
  back to the widened grid without warm-start or the baseline ratio
  otherwise, so strong common trends do not cut off the penalty grid or
  trap
  [`grpreg::gBridge()`](https://pbreheny.github.io/grpreg/reference/gBridge.html)
  in a bad local optimum), and warn on `N * T > p` fits whenever the
  selected `lambda_star` equals a positive smallest penalty on a
  multi-penalty grid; default estimates on many `N * T > p` panels
  change even without a strong trend, usually slightly but sometimes by
  more than a standard error, and fits can take longer; passing
  `lambda.min = 1e-3` (`1e-4` for `q = 1`) restores the previous grid
  ([\#701](https://github.com/gregfaletto/fetwfePackage/issues/701)).

- When all units of a treated cohort share a covariate value, such as a
  state-level covariate in a one-state cohort, rounding error in the
  cohort mean no longer counts as variation in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md).
  With `etwfe(add_ridge = TRUE)`, it could cut that cohort’s estimated
  effect to half or less, and it could also change
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  estimates. This was common on Apple Silicon; on Intel and AMD
  processors, it took a cohort with thousands of rows. Estimates on such
  panels can change. `twfeCovs(add_ridge = FALSE)` now stops if a
  covariate differs between units only by rounding error
  ([\#709](https://github.com/gregfaletto/fetwfePackage/issues/709)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  with `add_ridge = TRUE` now draw cross-validation folds and score
  out-of-fold MSE strictly on the real panel rows (keeping all ridge
  rows in every centered training fold) and build the penalty grid on
  the real-row scale for both cross-validation and BIC, preventing the
  appended ridge rows from shifting `lambda.max` or the selected
  penalty; a user-supplied `lambda.max` now represents the same penalty
  scale with and without `add_ridge = TRUE`, and existing
  `add_ridge = TRUE` estimates can change
  ([\#618](https://github.com/gregfaletto/fetwfePackage/issues/618)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  with `add_ridge = TRUE` now align post-fit ridge un-shrinking to
  `1 + lambda_ridge / (N * T - 1)` to match unit-variance column
  scaling, and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  now constructs its ridge rows on the standardized un-fused `beta`
  basis described in “Incorporating Direct Ridge Regularization into
  FETWFE” (so rescaling a custom `fusion_matrix` no longer changes
  `add_ridge = TRUE` fits) and applies the same un-shrink factor to
  `theta_hat` and `beta_hat`; existing `add_ridge = TRUE` estimates can
  change
  ([\#671](https://github.com/gregfaletto/fetwfePackage/issues/671),
  [\#612](https://github.com/gregfaletto/fetwfePackage/issues/612)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now stop when `covs` names the response, treatment, time, or unit
  column, or repeats a name. With the response in `covs`, they used to
  overwrite it with its first-period value and return a treatment effect
  of 0 or nearly 0 without a message. Some calls that used to work now
  stop too, and neither change altered their estimates: all four used to
  drop the time column from `covs` with a warning, and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  accepted a numeric covariate listed twice
  ([\#601](https://github.com/gregfaletto/fetwfePackage/issues/601)).

- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  and
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  now stop on input that they used to accept: a factor time, cohort, or
  response column, a unit ID that is `NA` or `NaN`, and a negative
  cohort, `-Inf` included. They also require distinct `out_names` that
  do not repeat a name in `covars`
  ([\#609](https://github.com/gregfaletto/fetwfePackage/issues/609)).

- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  and
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  now stop when cutting the time and cohort columns to whole numbers
  would change which rows are treated. A cohort of 2003.5 with yearly
  periods used to count as treated from 2003 without a message. They
  also stop on a text `"NaN"` time or cohort, which some platforms used
  to read as 0
  ([\#682](https://github.com/gregfaletto/fetwfePackage/issues/682)).

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  now rejects a fractional index in `assignment_interactions`, where it
  used to read a pair such as `c(1, 2.5)` as `c(1, 2)`
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- `fetwfe(q = 1)`, `betwfe(q = 1)` (on both the `"cv"` and `"bic"`
  routes), and the internal `q = 1` lasso nuisance used by
  high-dimensional `simultaneousCIs(method = "bootstrap")` now solve the
  lasso via `glmnet` instead of `grpreg::gBridge(gamma = 1)`, which
  could hold zeroed coefficients at zero along the path and violate the
  lasso optimality conditions. Existing `q = 1` estimates and
  high-dimensional bootstrap bands can change, and `q = 1` fits are
  faster. When `q = 1`, `lambda.min` (a fraction of `lambda.max`) must
  now be in `[0, 1)`, and valid BIC pairs with
  `lambda.max <= lambda.min < 1` are accepted. Because lasso paths allow
  coefficients to drop out and re-enter, `lambda_star_model_size` is no
  longer required to be at most `lambda.min_model_size`
  ([\#617](https://github.com/gregfaletto/fetwfePackage/issues/617)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  with `q < 1` now solve the bridge problem to a tighter tolerance.
  Existing estimates, standard errors, and selected features can change,
  and fits take longer. Both functions now warn when the solver stops
  before it has tried every penalty
  ([\#525](https://github.com/gregfaletto/fetwfePackage/issues/525)).

- `fetwfeWithSimulatedData(gls = FALSE)` no longer warns that
  `sig_eps_sq` and `sig_eps_c_sq` are ignored; they came from the
  simulated data, not from the caller
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now accept a balanced panel with a unit named `""` or `"NaN"`, where
  they used to stop and report that the unit did not cover all time
  periods
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now stop when a dummy column generated from a factor covariate has the
  name of the response, the time or unit column, a numeric covariate, or
  another dummy (for example factor `f` with level `B` next to a numeric
  covariate `f_B`), or when two levels give the same name (an explicit
  `NA` level next to a level `"NA"`). When the other column was a
  numeric covariate or another dummy,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  used one of the two columns twice without a message, while
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  stopped with an error about a rank-deficient design matrix unless
  `add_ridge = TRUE`. When it was the response, all four returned an
  effect of about 0
  ([\#599](https://github.com/gregfaletto/fetwfePackage/issues/599)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  and the functions that read their fits now accept a positive
  never-treated share of `1e-6` or less, as with one never-treated unit
  among more than a million
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- A model-based variance between `-1` and 0 now counts as 0, with a
  warning when it is below `-1e-10`. It could previously give a `NaN`
  standard error or one that was too small, or stop the call with an
  internal error
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now reject `sig_eps_sq = Inf` and `sig_eps_c_sq = Inf` with a named
  error. All four used to accept an infinite `sig_eps_c_sq` and could
  return a wrong estimate, with at most a warning about the standard
  errors. An infinite `sig_eps_sq` could fail later with an unclear
  error
  ([\#492](https://github.com/gregfaletto/fetwfePackage/issues/492)).

- With `se_type = "cluster"`,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  and
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  now give a warning and `NA` standard errors, instead of an error, when
  the Gram matrix turns out to be singular while the cluster-robust
  variance is being computed
  ([\#672](https://github.com/gregfaletto/fetwfePackage/issues/672)).

- With `calc_ses = FALSE` (for example `q = 1` or `gls = FALSE`),
  `catt_ses` is now named by cohort, and the missing standard errors are
  `NA_real_` instead of logical `NA`
  ([\#610](https://github.com/gregfaletto/fetwfePackage/issues/610)).

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  with `method = "bootstrap"` and `lambda_c = "cv"` no longer stops with
  `replacement has length zero` on a high-dimensional (`p >= NT`) fit
  with fewer than 5 units: the cross-validation now uses at most one
  fold per unit. `cv_time_budget` now also counts the feasibility check
  that runs before the folds
  ([\#667](https://github.com/gregfaletto/fetwfePackage/issues/667)).

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now preserves bootstrap return fields (`method`, `B`, `seed`,
  `multiplier`, and `regime = "fixed-p"`) on degenerate all-zero-support
  fits (fixed-`p` fits and high-dimensional
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  fits) under `method = "bootstrap"`, and restores exact symmetry and
  clamps correlation rounding overshoot with `|rho|` in `(1, 1 + 1e-8]`
  before calling `mvtnorm` instead of failing with a
  non-positive-semidefinite error or silently degrading to pointwise
  intervals
  ([\#668](https://github.com/gregfaletto/fetwfePackage/issues/668)).

- [`?simultaneousCIs`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now says that fixed-`p` bootstrap bands center on the fit’s own effect
  estimates, which are OLS estimates on
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fits, not a bridge estimate. The 1.38.0 entry for
  [\#309](https://github.com/gregfaletto/fetwfePackage/issues/309) calls
  the fixed-`p` estimate unbiased by selection consistency; that
  property is asymptotic and applies to
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  fits with `q` in (0, 1)
  ([\#637](https://github.com/gregfaletto/fetwfePackage/issues/637)).

- [`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md),
  [`plot.fetwfe_etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe_etwfe.md),
  and
  [`plot.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.betwfe.md)
  now display the two-line high-dimensional (`p >= NT`) post-selection
  under-coverage caveat as the ggplot caption for both
  `type = "event_study"` and `type = "catt"` whenever `conf_int = TRUE`
  and finite intervals are available for the displayed view, omitting it
  when `conf_int = FALSE` or no finite intervals are drawn
  ([\#461](https://github.com/gregfaletto/fetwfePackage/issues/461),
  [\#488](https://github.com/gregfaletto/fetwfePackage/issues/488)).

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) now also display
  the high-dimensional (`p >= NT`) post-selection caveat on
  `ci_type = "pointwise"` fits (using the
  `"these are post-selection intervals"` wording), matching degraded
  `ci_type = "simultaneous"` fits that display the same intervals
  ([\#488](https://github.com/gregfaletto/fetwfePackage/issues/488)).

- [`augment.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.fetwfe.md),
  [`augment.fetwfe_etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.fetwfe_etwfe.md),
  and
  [`augment.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.betwfe.md)
  now accept `tibble` and other `data.frame` subclasses (returning a
  plain `data.frame`), validate required columns and fit-time storage
  types, and verify a balanced panel with unique `(unit, time)` rows
  before aligning `.fitted` and `.resid`
  ([\#608](https://github.com/gregfaletto/fetwfePackage/issues/608)).

- [`augment()`](https://generics.r-lib.org/reference/augment.html) no
  longer errors with a row-count mismatch when given the original panel
  of a fit that had no never-treated units. It now drops the same
  periods the estimator dropped, with the same warning
  ([\#593](https://github.com/gregfaletto/fetwfePackage/issues/593)).

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now rejects `lambda_c = Inf` instead of silently computing identically
  zero high-dimensional nodewise directions (which omitted the debiasing
  correction, dropped the regression variance term, and could produce
  zero-width bands with `NA` adjusted p-values on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits with `p >= NT` under `method = "bootstrap"`, while returning
  unchanged results on
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits or when `p < NT` or `method = "analytic"`)
  ([\#614](https://github.com/gregfaletto/fetwfePackage/issues/614),
  [\#612](https://github.com/gregfaletto/fetwfePackage/issues/612)).

- [`tidy.cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortStudy.md)
  and
  [`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
  now honor `conf.int = FALSE` (default `conf.int = TRUE`), omitting
  `conf.low` and `conf.high` while keeping `selected` as the final
  column when present
  ([\#614](https://github.com/gregfaletto/fetwfePackage/issues/614),
  [\#613](https://github.com/gregfaletto/fetwfePackage/issues/613)).

- [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md),
  [`tidy.cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortStudy.md),
  and
  [`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
  now return 0-row plain data frames with `character(0)` `term` and
  `numeric(0)` `statistic` on zero-row inputs instead of failing in
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html)
  ([\#614](https://github.com/gregfaletto/fetwfePackage/issues/614)).

- [`?cohortTimeATTs`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  now says that a `se_type = "cluster"` fit computes cell standard
  errors with the cluster-robust sandwich, not the model-based formula.
  The plain-text help shows the formula in place of its LaTeX source
  ([\#564](https://github.com/gregfaletto/fetwfePackage/issues/564)).

- The high-dimensional advice in the
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  singular-Gram error and in
  [`?eventStudy`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)’s
  `ci_type` entry now recommends the bootstrap only for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits; no valid high-dimensional band exists for the other estimators
  ([\#538](https://github.com/gregfaletto/fetwfePackage/issues/538)).

- `simultaneousCIs(..., method = "bootstrap")` now centers per-unit
  regression influence functions before drawing multiplier-bootstrap
  sup-t replicates and computing their studentization scale (matching
  Theorem `debiased.highdim.joint.thm`), removing rank-1 correlation
  distortion on high-dimensional (`p >= NT`) fits while keeping
  fixed-`p` results and per-effect standard errors unchanged
  ([\#670](https://github.com/gregfaletto/fetwfePackage/issues/670)).

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) no longer label the
  ATT standard error “(conservative)” on a fit that used `indep_counts`.
  With `indep_counts`, `se_type = "conservative"` gives the default
  standard error
  ([\#565](https://github.com/gregfaletto/fetwfePackage/issues/565)).

## Version 1.57.0 (2026-12-08)

CRAN release: 2026-12-14

### Breaking changes

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and their `*WithSimulatedData()` wrappers now require finite `q` in
  `(0, 1]` (instead of `(0, 2]`) and accept integer `q = 1L` without a
  C-level error, leaving fits for double `q` in `(0, 1]` unchanged;
  `q > 1` is no longer accepted because
  [`grpreg::gBridge()`](https://pbreheny.github.io/grpreg/reference/gBridge.html)’s
  locally-linear-approximation solver can spuriously zero coefficients
  or collapse to zero when `q > 1`
  ([\#606](https://github.com/gregfaletto/fetwfePackage/issues/606)).

- The minimum supported R version is now 4.4.0, raised from 4.1.0
  ([\#427](https://github.com/gregfaletto/fetwfePackage/issues/427)).
  The previous floor had never been tested. 4.4.0 is the oldest R for
  which CRAN offers an installable `Matrix`, a hard dependency of
  `fetwfe`. Users on R 4.3.2 or 4.3.3, whose bundled `Matrix` (1.6-1.1
  and 1.6-5 respectively) already satisfies `fetwfe`’s constraint, could
  install until now and are the ones this change affects. Continuous
  integration now runs the package’s checks on the declared minimum, so
  it is verified rather than asserted.

- **A fit whose variance invariant is broken now errors where it used to
  succeed**
  ([\#470](https://github.com/gregfaletto/fetwfePackage/issues/470)).
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fail at call time when a diagonal entry of the simultaneous band’s
  joint covariance falls below `-1`, and a fit where only the
  event-study family is affected still returns but then fails when
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) or
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) renders its
  band. Both previously returned a silently degraded interval — see the
  bug fix below. Such a fit can still be obtained with
  `ci_type = "pointwise"`, which skips the simultaneous band entirely,
  and the error message says so. Under `options(warn = 2)` the threshold
  is not `-1` but `-1e-10`: the warning tier fires there, and because
  the band helpers deliberately re-raise that warning outside their own
  error handling, `warn = 2` converts it into an error that propagates.
  Nothing changes on well-conditioned data, where no tier fires at all.

- **A fit whose cohort-probability variance is catastrophically negative
  now errors where it used to return**
  ([\#474](https://github.com/gregfaletto/fetwfePackage/issues/474)).
  This is the same bound as the previous item, applied to the other half
  of the variance:
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fail at call time when the cohort-probability variance — the piece
  contributed by estimating, rather than knowing, each treated cohort’s
  share of the units — falls below `-1`, and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  fail the same way on the routes that reach it. Unlike the previous
  item this bound also lands on `se_type = "default"` with
  `ci_type = "pointwise"`, the one combination that had no fit-blocking
  variance diagnostic at all. Only the simultaneous-band site’s error
  names a way to obtain a fit anyway; at the other three there is no
  argument that skips the calculation, so the message says nothing it
  cannot deliver. Nothing changes on well-conditioned data, where no
  tier fires at all.

- **A fit serialized by a released version is no longer readable by
  every method, and the failure is not uniform across the classes**
  ([\#460](https://github.com/gregfaletto/fetwfePackage/issues/460)).
  The new `catt_band_applied` slot is required by the class validators,
  exactly as `ci_type` has been since 1.16.0, so an object saved by an
  older version is missing it. Measured, per class and per method: on
  `fetwfe` and `betwfe`, [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) all raise
  `malformed <class> object. Missing slot(s): catt_band_applied`. On
  `twfeCovs` only
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) raises it —
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) refuse
  the class rather than the slot, and
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) **do not raise at
  all**, because those two run no validator. An old `twfeCovs` fit whose
  band genuinely applied therefore prints `[pointwise 95% CI]` over a
  real simultaneous band, silently. That is the conservative direction —
  the label understates the coverage rather than overstating it — but it
  is a silent relabel and not an error. Refit rather than reload; there
  is no migration for a serialized object.

- **[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  estimates no longer depend on the units of the response**
  ([\#428](https://github.com/gregfaletto/fetwfePackage/issues/428)).
  Both fit the bridge penalty with `grpreg`, whose lambda grid and
  absolute threshold `delta` together made the estimate depend on the
  response’s units; either can return the null model for a response
  whose values are very small. Both estimators now divide the
  GLS-transformed response by the noise standard deviation, the square
  root of `sig_eps_sq` (estimated or supplied), before the fit and scale
  the coefficients back, on both the cross-validation and BIC routes.
  Multiplying the response by any `c > 0`, and a supplied variance by
  `c^2`, now multiplies every estimate, standard error and interval
  bound by `c`. The reported lambda values stay in the response’s units,
  and on the BIC route a supplied `lambda.max` without `add_ridge` keeps
  its scale in the response’s units (the BIC scoring fix in
  [\#590](https://github.com/gregfaletto/fetwfePackage/issues/590) below
  can change which lambda is selected when unit-level variance is
  positive). Because a `sig_eps_sq` supplied together with
  `sig_eps_c_sq` now also sets where the lambda grid sits, a variance
  supplied in the wrong units can move the estimates, not only their
  standard errors. `fetwfe(gls = FALSE)` fits, which estimate no noise
  variance, are not standardized and still depend on the units
  ([\#490](https://github.com/gregfaletto/fetwfePackage/issues/490)).
  The `q = 1` nuisance behind the high-dimensional bootstrap band of
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  is standardized too, by the response’s standard deviation, so it no
  longer depends on the units either. Existing estimates move.

- **`add_ridge = TRUE` no longer inflates the estimates of a response
  with large values**
  ([\#428](https://github.com/gregfaletto/fetwfePackage/issues/428)).
  The ridge penalty was proportional to the variance components, so it
  grew with the square of the response’s scale, and the estimators then
  multiply their coefficients by one plus that penalty. For a response
  with large values,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  returned inflated estimates and distorted standard errors,
  increasingly so as the values grew, and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  could fail with a `grpreg` convergence error. The penalty is now
  unit-free.

- **Cross-validated
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  estimates can move, at the default `cv_seed` and at any other**
  ([\#524](https://github.com/gregfaletto/fetwfePackage/issues/524)):
  their cross-validation folds, and those of the high-dimensional
  bootstrap band of
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  are now drawn over an order of the units computed from the data rather
  than from their sorted IDs, so relabeling the units no longer changes
  which penalty cross-validation selects, except through REML’s small
  dependence on unit order when the noise variances are estimated
  ([\#535](https://github.com/gregfaletto/fetwfePackage/issues/535)).

- `debiasedATT` and `debiasedATTWithSimulatedData` were withheld from
  the exported API;
  [\#527](https://github.com/gregfaletto/fetwfePackage/issues/527)
  tracks their re-export.

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and `simultaneousCIs(family = "event_study")` omit event times no
  cohort reaches, rather than reporting an estimate of 0 there, so a
  `se_type = "conservative"` band without `indep_counts` no longer
  counts them
  ([\#515](https://github.com/gregfaletto/fetwfePackage/issues/515)).

- `simultaneousCIs(family = "cohort")` labels each cohort by its time
  value, as [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  does, not by its period position
  ([\#506](https://github.com/gregfaletto/fetwfePackage/issues/506)).

- [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  returns class `"fetwfe_etwfe"` instead of `"etwfe"`, so loading fetwfe
  no longer changes how the etwfe package’s fits print, summarize, tidy
  or plot; `inherits(fit, "etwfe")` is `FALSE` for new fits,
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  fits saved by earlier versions lose fetwfe’s methods and must be
  refit, and the method help topics are renamed, for example to
  [`?tidy.fetwfe_etwfe`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.fetwfe_etwfe.md)
  ([\#523](https://github.com/gregfaletto/fetwfePackage/issues/523)).

### Defensive improvements

- A negative cohort-probability variance is no longer discarded in
  silence
  ([\#474](https://github.com/gregfaletto/fetwfePackage/issues/474)).
  The variance of a treatment-effect estimate is the sum of two pieces,
  and the second — the variance inherited from estimating each treated
  cohort’s share of the units — is non-negative in exact arithmetic but
  can come out negative in floating point. Three internal sites clipped
  such a value to zero and reported nothing: the overall-ATT variance
  for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  the same quantity for
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  and the cohort-probability block of the simultaneous band. All three
  now carry the same two-tier diagnostic the cluster-sandwich sites have
  carried since version 1.11.2: a negative at the scale of
  floating-point cancellation is still clipped silently, a larger one
  warns and names the site, the value and the offending index, and one
  below `-1` is an error. The estimates themselves are unchanged. See
  the breaking change above for what a fit that hits the error tier now
  does.

- Several errors raised from inside the package now say something useful
  ([\#431](https://github.com/gregfaletto/fetwfePackage/issues/431)). A
  bad `T`, `G`, `d`, `density` or `eff_size` passed to
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  or
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  prints the message on its own, instead of prefixing it with the name
  of an internal validator and a list of formal names that are not the
  values you supplied. A failed internal assertion inside the
  treatment-effect machinery now names the function that failed;
  previously it reported an anonymous function and pasted every
  argument’s value into the error, so the printed message ran past a
  million characters and a caller who captured the condition with
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) held on to
  roughly half a megabyte of matrices. Three latent hazards became loud
  rather than silent: two internal size helpers reject a non-scalar or
  non-numeric argument instead of returning a wrong count, the
  cross-validation helper checks that the penalty index it selected
  really is the one cross-validation chose instead of quietly
  substituting the nearest, and the standard-error recomputation helper
  requires a usable message before it can fail with an empty one.
  Finally, the “standard errors will not be calculated” message emitted
  when the Gram matrix on the selected features is singular is now
  stored once and read by all three places that emit it, so the copies
  cannot drift apart.

- An out-of-range seed now fails with the package’s own message, at
  every door
  ([\#440](https://github.com/gregfaletto/fetwfePackage/issues/440)).
  [`set.seed()`](https://rdrr.io/r/base/Random.html) can represent only
  a 32-bit signed integer, so a larger magnitude previously produced
  base R’s `NAs introduced by coercion to integer range` warning
  followed by an opaque `supplied seed is not a valid integer` error —
  neither of which names the offending argument or states the limit.
  Every argument that carries a seed into the random-number generator is
  now range-checked against `+/- .Machine$integer.max` and reports, for
  example,
  `seed must be within +/- .Machine$integer.max (2147483647); got 3000000000`.
  The covered arguments are `seed` on
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md),
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  and
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md);
  `cv_seed` on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (and their `*WithSimulatedData()` wrappers), which now fails during
  input validation alongside any other bad argument in the same call
  instead of part-way through the fit at the cross-validation fold
  seeding; and `B` and `seed` on
  `simultaneousCIs(method = "bootstrap")`. An out-of-range `B`
  previously became `NA_integer_` and surfaced several frames later as
  the cryptic `vector size cannot be NA`. The boundary is strict, so
  exactly `.Machine$integer.max` is still accepted. On the four
  data-generation doors, `NULL` / `NA` / `NaN` still mean “draw from the
  ambient generator”, and this is a **range** check only — a
  non-integral seed such as `1.5` is still truncated silently by
  [`set.seed()`](https://rdrr.io/r/base/Random.html), as before;
  `cv_seed` and the bootstrap `B` / `seed` reject those values as they
  always have. The one input that used to work and no longer does is a
  non-integral magnitude between `.Machine$integer.max` and `2147483648`
  (`2147483647.9`, say), which previously truncated to `2147483647L` and
  drew from a different seed than the one supplied.

- A high-dimensional simultaneous band that is really the post-selection
  fallback now says so
  ([\#433](https://github.com/gregfaletto/fetwfePackage/issues/433)).
  When the full design is high-dimensional (`p >= NT`), only one route
  returns a uniformly valid band: a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit under `method = "bootstrap"`, the desparsified construction. Every
  other combination falls back to the fixed-`p` selected-support band,
  which a coverage study
  ([\#308](https://github.com/gregfaletto/fetwfePackage/issues/308))
  measures at roughly 0.09 against 0.95 nominal even when the selected
  support is low-dimensional.
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  now emit a warning naming the applicable remedy on every such call —
  previously only `simultaneousCIs(method = "bootstrap")` on a
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit did, leaving the analytic default, which is the route users
  actually take, and a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit on that default, silent.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) note it in their
  output, under the CATT preview, for the interactive reader who sees
  the band on screen rather than extracting it. The warning carries the
  condition class `"fetwfe_highdim_postselection_band"`, so it can be
  caught or muffled precisely with
  [`withCallingHandlers()`](https://rdrr.io/r/base/conditions.html)
  rather than by matching its text; fitting with
  `ci_type = "simultaneous"` stays silent, and
  [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) /
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) do not repeat
  it on every render. No estimate, band, standard error, or selected
  support changes; what changes is that a result already known to be
  unreliable is now announced.

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  no longer spin forever on a legal but degenerate `density`
  ([\#436](https://github.com/gregfaletto/fetwfePackage/issues/436)):
  selecting the nonzero coefficients is rejection sampling whose
  expected number of attempts grows without bound as `density`
  approaches 0, so a value such as `1e-300` — which the argument checks
  accept — previously never returned, with no message and no error, and
  the retry is now capped at 10,000 attempts and fails with a message
  naming the attempt count, the coefficient-vector length and the
  `density` supplied.

- [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  no longer spin forever at the smallest `N` their argument checks admit
  ([\#436](https://github.com/gregfaletto/fetwfePackage/issues/436)):
  allocating `N` units among `G + 1` groups is also rejection sampling,
  and at `N = G + 1` every group must receive exactly one unit, which
  happens with probability 4.8e-13 at `G = 30`, so the draw is now
  capped at 1,000,000 attempts and fails with a message naming `N`, `G`,
  the per-group bar it could not clear, the attempt count and the way
  out — at small `G`, increasing `N` by about 25% takes the expected
  number of draws from hundreds of thousands or millions to under 200,
  though the headroom needed grows with `G`.

- **Some
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  calls that used to succeed now error instead**
  ([\#436](https://github.com/gregfaletto/fetwfePackage/issues/436)). No
  cap can serve every admissible `N`, and the retry cost near the
  smallest admissible sizes is a smooth distribution rather than a clean
  split between workable and hopeless — so bounding it necessarily cuts
  off the slowest successes along with the calls that never finish.
  Measured over ten seeds at `G = 14`, `T = 15`, `d = 1`, `N = 15` — the
  default mode, no `guarantee_rank_condition` — ten of ten succeeded
  before, in a median of 0.96 seconds, and eight of ten succeed now. The
  same happens at the `guarantee_rank_condition = TRUE` sizes. If a
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  call near `N = G + 1` or `N = (G + 1)(d + 1)` starts failing, raise
  `N`: this is the cost of never hanging, and the error names the way
  out.

- A missing value passed to
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  or
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  now names the argument at fault
  ([\#436](https://github.com/gregfaletto/fetwfePackage/issues/436)). A
  typed `NA` such as `NA_real_` or `NA_integer_`, and `NaN`, satisfy
  [`is.numeric()`](https://rdrr.io/r/base/numeric.html), so all five of
  `T`, `G`, `d`, `density` and `eff_size` slipped past the argument
  checks; for the first four the comparison that followed evaluated to
  `NA` and R raised `missing value where TRUE/FALSE needed`, while
  `eff_size` — whose check makes no comparison — passed validation
  outright and failed later inside the coefficient assembly. What these
  functions accept is unchanged: every such input already failed, just
  without saying which argument was at fault.

- Given a fit from the etwfe package,
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  raise an error naming its class and the functions a fit must come
  from, instead of reporting missing slots and asking for an issue
  ([\#523](https://github.com/gregfaletto/fetwfePackage/issues/523)).

### Bug fixes

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  and their `*WithSimulatedData()` wrappers now always return a named
  `catt_hats` vector even when `calc_ses` is `FALSE` (for example
  `q = 1` in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  or
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  `gls = FALSE` in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  or a singular Gram matrix)
  ([\#571](https://github.com/gregfaletto/fetwfePackage/issues/571)).

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) no longer label a
  confidence-interval preview `simultaneous` when no simultaneous band
  was applied
  ([\#460](https://github.com/gregfaletto/fetwfePackage/issues/460)).
  Both preview headers were labeled from the fit’s `ci_type` slot, which
  records the argument the user passed and not what the band
  construction actually produced, so a fit whose band came back `NULL` —
  including one whose reported bounds are all `NA` — announced a
  family-wise coverage guarantee that the displayed intervals do not
  have. Fitted objects now carry a new logical slot `catt_band_applied`,
  recording whether the fit-time cohort-family band was written into
  `catt_df`, and the data frame
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  returns carries the logical attribute `attr(., "band_applied")` for
  its own family; each preview header is labeled from the signal
  belonging to the family it describes. The two are separate because the
  two bands are built from different contrast matrices over the same
  covariance and fail independently. **One visible consequence beyond
  the failure case:** on an ordinary fit whose cohort band applies while
  its event-study band was never requested — which happens whenever the
  bridge selects nothing on the event-study support — the event-study
  preview header now reads `[pointwise 95% CI]` where it previously read
  `[simultaneous 95% CI]`. That header was wrong before and is right
  now; the intervals under it have not changed. `ci_type` itself is
  unchanged, and still reports what was requested. The high-dimensional
  post-selection caveat introduced in
  [\#433](https://github.com/gregfaletto/fetwfePackage/issues/433) is
  still rendered on a `p >= N*T` fit whose band was not applied — the
  pointwise intervals shown there still under-cover — but it now
  describes those intervals rather than a band that does not exist.

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  on a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit no longer returns `NaN` or an understated standard error when the
  per-event-time cohort-probability variance goes negative
  ([\#474](https://github.com/gregfaletto/fetwfePackage/issues/474)).
  That quantity was the one place in the family with no floor at all —
  its ETWFE and BETWFE counterpart has floored the same quantity since
  version 1.11.0, but does so inside a shared helper, so the two routes
  looked identical from the caller. A negative therefore reached
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html) and produced `NaN`;
  under `se_type = "conservative"` it produced `NaN` for *any* negative,
  however small, because that branch takes the square root of a product
  of the two variance pieces; and when the regression piece was large
  enough to keep the sum positive, the reported standard error was
  silently too small, with no `NaN` to notice. The value is now floored
  at zero and diagnosed like every other member of the family, so the
  affected event times report the standard error implied by the
  regression piece alone rather than a wrong number or none. Estimates
  are unchanged, as are standard errors on well-conditioned data.

- A broken variance invariant on the simultaneous-confidence-band path
  no longer passes silently
  ([\#470](https://github.com/gregfaletto/fetwfePackage/issues/470)).
  The joint covariance behind
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  floored its diagonal at zero with no signal, so a negative variance —
  impossible in exact arithmetic, since the cluster-robust sandwich is a
  sum of outer products — returned a confidence interval collapsed to a
  point at the estimate. Left as they were, the internal routes that fit
  a band during
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  and during [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) /
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) would have
  swallowed the new signal as well: a failure inside the band
  construction degrades there to the **pointwise** interval under a
  `[simultaneous 95% CI]` header — a narrower interval, so it would have
  over-rejected. That fallback is deliberate and is unchanged for an
  ordinary error; what is new is that the two conditions described next
  are classed, so those routes let exactly those two through instead of
  absorbing them. Those floors now carry the same two-tier diagnostic
  the scalar cluster-sandwich sites have carried since version 1.11.2:
  negatives at the scale of floating-point cancellation are still
  clipped silently, a larger one warns, and one below `-1` is an error,
  with one aggregated condition per call naming the offending effects
  and the most negative value. The estimates themselves are unchanged,
  and nothing changes on well-conditioned data, where no tier fires at
  all. See the breaking change above for what a fit that hits the error
  tier now does.

- The simultaneous bands of a fit’s `catt_df` (and so of
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)),
  of
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  (and so of [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)) and of
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  narrowed toward, and at small enough values fell back to, the
  pointwise band, with `NA` adjusted p-values and no warning, for a
  response with small values, and no longer do
  ([\#489](https://github.com/gregfaletto/fetwfePackage/issues/489)).

- Under `se_type = "conservative"` without `indep_counts`,
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  gave a finite adjusted p-value to a custom contrast whose variance is
  only rounding error, which weights that cancel across cells the bridge
  fused to one value can leave; it now gives `NA`, as the default
  `se_type` and `method = "bootstrap"` already did
  ([\#489](https://github.com/gregfaletto/fetwfePackage/issues/489)).

- In
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  a `"custom"` family whose rows’ weights were very small, or differed
  in size by a large factor, lost its simultaneous band or some adjusted
  p-values, because those rows counted as zero-variance; each row is now
  judged relative to its own weights
  ([\#501](https://github.com/gregfaletto/fetwfePackage/issues/501)).

- `plot(type = "catt")` stopped with
  `Discrete values supplied to continuous scale` under `ggplot2` 3.5.x
  on a fit without standard errors, such as a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  or
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  fit with `q = 1` or a `fetwfe(gls = FALSE)` fit, and now plots it,
  including such a fit saved before this change; `ggplot2` 4.0.3 was not
  affected
  ([\#505](https://github.com/gregfaletto/fetwfePackage/issues/505)). On
  such fits made with this version, the `se`, `ci_low` and `ci_high`
  columns of `catt_df` and of
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md),
  and [`tidy()`](https://generics.r-lib.org/reference/tidy.html)’s
  `std.error`, are numeric `NA` rather than logical `NA`; a saved fit
  keeps the types it was stored with.

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  and the fit-time cohort band are right on panels whose time codes do
  not step by 1, such as biennial, gapped or YYYYMM codes
  ([\#506](https://github.com/gregfaletto/fetwfePackage/issues/506)).

- The max-T adjusted p-values of the analytic simultaneous bands
  (`simultaneousCIs()$adjusted_p_values`, and the `catt_df` and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  p-values under `ci_type = "simultaneous"`) no longer fall below the
  pointwise p-value or above its Bonferroni bound, and those bands’
  critical value stays between the pointwise and the Bonferroni critical
  values
  ([\#551](https://github.com/gregfaletto/fetwfePackage/issues/551)).

- Analytic simultaneous bands
  ([`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html)) now scale
  [`mvtnorm::GenzBretz()`](https://rdrr.io/pkg/mvtnorm/man/algorithms.html)
  budgets with family size, tighten critical-value tolerances at small
  `alpha` (and below `alpha = 0.04` for small families `m < 8`) and
  adjusted-p-value tolerances where `m * p < 0.01`, seed each adjusted
  p-value independently so adjusted p-values do not vary with `alpha`,
  retry a checked miss once below the budget cap (keeping the larger
  valid critical-value quantile), and signal a classed
  `fetwfe_mvtnorm_tolerance` warning (an error under
  `options(warn = 2)`) if a checked integration still misses tolerance;
  below `alpha = 0.01`, larger families can take seconds to minutes per
  call (and [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) recompute the
  event-study band each time;
  `simultaneousCIs(..., method = "bootstrap")` avoids the integration)
  ([\#579](https://github.com/gregfaletto/fetwfePackage/issues/579)).

- [`augment()`](https://generics.r-lib.org/reference/augment.html) for
  `fetwfe`, `fetwfe_etwfe`, and `betwfe` fits now includes the fitted
  intercept (`- sum(colMeans(X_ints) * beta_hat)`), so `.fitted` and
  `.resid` match the column-centered fit instead of shifting by
  `colMeans(X_ints) %*% beta_hat`
  ([\#591](https://github.com/gregfaletto/fetwfePackage/issues/591)).

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  with `lambda_selection = "bic"` now score each candidate `lambda` with
  the un-whitened intercept instead of the GLS-whitened intercept;
  existing `lambda_selection = "bic"` estimates with positive unit-level
  variance can move
  ([\#590](https://github.com/gregfaletto/fetwfePackage/issues/590)).

- Factor covariates in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now drop unused levels after removing first-period-treated units and
  applying the first-period covariate rules, so an unused or dropped
  first declared level no longer produces collinear indicators that
  shift
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  estimates or trigger rank-deficiency errors in
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md);
  existing estimates with an unused or dropped first factor level can
  move
  ([\#589](https://github.com/gregfaletto/fetwfePackage/issues/589)).

- `NA` values in factor covariates now follow the same first-period rule
  as numeric covariates (later-period `NA`s are ignored; a first-period
  `NA` drops the factor with a warning) instead of stopping with a
  row-count mismatch error, and single-level factors are now dropped
  with the constant-covariate warning instead of stopping with a
  contrasts error
  ([\#589](https://github.com/gregfaletto/fetwfePackage/issues/589)).

### Internal

- The remaining six items of the test-power audit that followed the
  [\#400](https://github.com/gregfaletto/fetwfePackage/issues/400)/#401
  single-sourcing campaign now have coverage, closing
  [\#429](https://github.com/gregfaletto/fetwfePackage/issues/429). Six
  classes of mutation to shipped code are now caught by the test file
  that claims the contract, where before they were invisible to it —
  entirely so for five of the six, and for nine of the sixteen argument
  checks in the sixth: deleting the shared C6/C8 dimension check from
  the `etwfe`, `betwfe` or `twfeCovs` validator; three separate defects
  in the internal helper that computes the in-sample and independent ATT
  pair; flipping the flag that keeps an ordinary fit silent when the
  bridge penalty zeroes every treatment effect in the high-dimensional
  regime; adding, removing or reordering a column of the degenerate
  confidence-band data frame; dropping the `drop = FALSE` that keeps a
  single-column selection matrix a matrix on the `fetwfe` branch; and
  weakening any of the sixteen scalar argument checks that
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  share.
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)’s
  own standard-error path also gained an absolute pinned value on each
  of the cross-accessor guardrail’s six fixtures, so it no longer rests
  only on agreement with the other accessors — an agreement a further
  consolidation would hollow, exactly as the
  [\#400](https://github.com/gregfaletto/fetwfePackage/issues/400) fold
  already hollowed the anchors before it. Tests only: no file under `R/`
  is touched and no estimator behavior changes.

- Eight small defects found by a late audit of the
  [\#400](https://github.com/gregfaletto/fetwfePackage/issues/400)/#401
  single-sourcing work are fixed together
  ([\#431](https://github.com/gregfaletto/fetwfePackage/issues/431)).
  Two of them finish that campaign: the pre-treatment column-count
  formula, which an earlier off-by-one bug had already been traced to,
  is now read from its single owner at the last two places that still
  re-derived it inline, and the three sites that deliberately re-derive
  it as a cross-check say so in a comment. The C6 dimension contract
  checks shared by the `etwfe`, `betwfe` and `twfeCovs` validators now
  read every slot exactly rather than by prefix, so a malformed object
  can no longer match a differently-named slot and pass a check it
  should fail. Neither changes any result: the estimators return
  numerically identical output on both the simulated and the real-data
  examples.

- The high-dimensional nodewise (desparsified-lasso) solve is now
  single-sourced in one internal primitive shared by both
  simultaneous-band bootstrap channels, so the regression and propensity
  channels cannot drift apart on the penalty scale or the convergence
  diagnostics
  ([\#366](https://github.com/gregfaletto/fetwfePackage/issues/366)).

- The five rendering pieces shared by
  [`print()`](https://rdrr.io/r/base/print.html) and `print(summary())`
  — the standard-error qualifier, the simultaneous-versus-pointwise band
  label, the overall-ATT Wald interval, the truncated-preview block, and
  the Model Details block — are each now emitted from one place instead
  of being written twice, so an edit to one report can no longer land
  without the other
  ([\#439](https://github.com/gregfaletto/fetwfePackage/issues/439)).
  Printed output is unchanged: byte-identity was verified across 28
  renderings spanning all four estimator classes, both report paths,
  every `se_type` and `ci_type`, and all four truncation footers. The
  Wald-interval helper is shared with
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)’s
  `conf.int` columns. `twfeCovs` gained the print and summary snapshot
  tests it had never had, and the `"pointwise"`, `"cluster-robust"` and
  `"conservative"` labels are now pinned on both report paths. The one
  behavior change is on malformed input: a `Model Details` block whose
  dimension fields are missing or `NULL` now raises a named error
  instead of silently omitting the affected row, which in practice is
  reachable only from a
  [`summary()`](https://rdrr.io/r/base/summary.html) object saved by a
  release predating the internal `R` -\> `G` rename.

- The range rule above and its error wording are single-sourced in two
  new internal helpers in `R/utility.R`, `.exceeds_integer_max()` and
  `.format_int_max_range()`, so the boundary cannot later be tightened
  in one copy only and the value-formatting guards cannot be applied to
  some sites but not others
  ([\#440](https://github.com/gregfaletto/fetwfePackage/issues/440)).

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now reports the `B` error ahead of the `seed` error when both
  arguments are invalid, because the new `B` range check precedes the
  pre-existing whole-number check on `seed`. Previously a call with an
  out-of-range `B` and a non-integral `seed` reported the `seed` message
  ([\#440](https://github.com/gregfaletto/fetwfePackage/issues/440)).

- The four `*WithSimulatedData()` wrappers no longer repeat the
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) calls their
  estimator cores already perform — nine deletions across `se_type`,
  `ci_type`, and `fusion_structure` — so each of those arguments is
  validated in exactly one place. Abbreviations still resolve
  (`se_type = "conserv"` still yields `"conservative"`). One
  user-visible consequence: when both `simulated_obj` and `se_type` are
  invalid, the reported error is now the `simulated_obj` one rather than
  the `se_type` one
  ([\#440](https://github.com/gregfaletto/fetwfePackage/issues/440)).

- The error
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  raises on a singular Gram matrix is now written once instead of twice
  ([\#429](https://github.com/gregfaletto/fetwfePackage/issues/429)).
  The live text and the test that pins it were two hand-kept copies of
  the same sentence, so rewriting the live one left the whole test suite
  green. The shared internal constant is named for the analytic method,
  because the bootstrap path raises a different error and this one’s
  advice — switch to `method = "bootstrap"` — would be wrong there. The
  guardrail on the shared standard-error scaffold also regained the
  detection power it lost when that scaffold was consolidated: absolute
  standard errors are now pinned on all six of its fixtures rather than
  two, and the policy that
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  report `NA` standard errors where
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  raises an error is asserted at those three functions rather than only
  at the internal helper behind them. No estimator behavior changes.

- Every pull request and every push to `main` now runs
  `R CMD check --as-cran` on six operating-system and R-version
  combinations — macOS, Windows, and Ubuntu on R release, plus Ubuntu on
  `devel`, `oldrel-1`, and `oldrel-2` — where previously the package was
  checked on one machine only
  ([\#427](https://github.com/gregfaletto/fetwfePackage/issues/427)). A
  NOTE fails the build, matching the local gate.

- The first run of that matrix found four assertions in
  `tests/testthat/test-gls-kronecker-block-apply-165.R` that required
  the block-apply GLS transform to agree with an explicit-Kronecker
  reference *exactly*, and they now allow round-off instead
  ([\#427](https://github.com/gregfaletto/fetwfePackage/issues/427)).
  The two sides are mathematically equal but are different sequences of
  floating-point operations, so bit-identity between them is a property
  of the linear-algebra library rather than of correctness: the
  assertions passed on macOS and Windows and failed on all four Linux
  jobs, by 1 to 4 units in the last place (max absolute difference
  4.44e-16 on values of order 1). This corrects the claim in the 1.10.0
  entry for
  [\#165](https://github.com/gregfaletto/fetwfePackage/issues/165) that
  the identity was “verified bit-identical (16-digit parity)”. No
  estimator behavior changed.

## Version 1.56.18

### Defensive improvements

- Defense-in-depth hardening
  ([\#403](https://github.com/gregfaletto/fetwfePackage/issues/403)).
  Six latent robustness fixes, one per bullet below, plus one documented
  acceptance that needed no behavior change — none reachable as a live
  bug through the shipped entry points, but each a trap for future
  changes or unusual-but-legal inputs:
  - `getBetaBIC()` (the `lambda_selection = "bic"` path) now floors the
    residual MSE at `.Machine$double.eps * var(y)` and warns when a
    lambda interpolates the response, instead of producing `BIC = -Inf`
    (which would win the selection unconditionally, ignoring model
    size). The floor is relative to the response’s own scale, so it is
    invariant to the units of `y`.
  - `getGramInv()` no longer drops its selected-treatment Gram
    sub-matrix to a scalar when a single treatment feature is selected,
    so its dimension assertions actually check that degenerate case.
  - `simultaneousCIs(method = "bootstrap")` now reports an actionable
    “not invertible” error (instead of a bare LAPACK error) when the
    centered Gram on the selected support is singular, and carries the
    underlying error text along with it.
  - The internal propensity influence-function helper’s cohort-count
    guard now actually rejects a non-integral `N * cohort_probs_overall`
    (the previous condition was a tautology and never fired). The helper
    is shared by `simultaneousCIs(method = "bootstrap")` and
    `debiasedATT(method = "bootstrap")`, and its error now names
    whichever of the two you called.
  - [`augment()`](https://generics.r-lib.org/reference/augment.html) no
    longer requires the unused `covs` slot, so a hand-built or legacy
    fit carrying `covs = NULL` is accepted. (A covariate-free `d = 0`
    fit from the shipped entry points stores `character(0)` and was
    already accepted.)
  - The internal expected-cohort-probability helper validates its
    `distribution` argument before seeding, so an invalid `distribution`
    combined with a non-`NULL` seed no longer advances the caller’s
    random-number stream before erroring (the counterpart of the
    [\#399](https://github.com/gregfaletto/fetwfePackage/issues/399)
    seed-before-validation fix). The validation now goes through
    [`match.arg()`](https://rdrr.io/r/base/match.arg.html) (the package
    idiom), so the argument also accepts unambiguous partial matches —
    `"gauss"` resolves to `"gaussian"` — where it previously required an
    exact string.

## Version 1.56.17

### New features

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  gains a `cv_time_budget` argument (default `Inf`) — the same
  wall-clock backstop
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  already offered
  ([\#384](https://github.com/gregfaletto/fetwfePackage/issues/384)).
  Under `lambda_c = "cv"` it caps the cross-validation that selects the
  high-dimensional (`p >= NT`) nodewise penalty, falling back to the
  theory scale (`lambda_c = 1.0`) with a warning if the budget fires, so
  an adversarial high-dimensional draw cannot spin indefinitely through
  the band path. When `lambda_c = "cv"` the band object now also carries
  `$lambda_cv` (the cross-validation diagnostics), matching
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md).
  ([\#402](https://github.com/gregfaletto/fetwfePackage/issues/402))

- `debiasedATT(method = "bootstrap")` now supports `indep_counts`
  (two-sample) fits, which it previously refused. The wild bootstrap
  perturbs the cohort-weight channel on its own independent multiplier
  stream over the reconstructed count-sample units
  (`sum(indep_counts) == N` is enforced), reproducing the two-sample
  propensity variance — the identical construction
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  already ran on such fits. The default analytic SE is unchanged.
  ([\#402](https://github.com/gregfaletto/fetwfePackage/issues/402))

## Version 1.56.16

### Bug fixes

- `processFactors()` (used when a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fit includes factor covariates) now names the dummy columns with the
  documented `factorVar_levelName` scheme (e.g. `group_B`), instead of
  leaking the internal `model.matrix` term label
  (e.g. `group_pdata[[v]]B`). This corrects the constructed
  design-matrix column names (`colnames(fit$internal$X_ints)`); the
  returned coefficient vector is unnamed, so
  [`summary()`](https://rdrr.io/r/base/summary.html) /
  [`coef()`](https://rdrr.io/r/stats/coef.html) output is unchanged.
  ([\#399](https://github.com/gregfaletto/fetwfePackage/issues/399))
- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  /
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  no longer advance the caller’s ambient random-number stream when they
  reject an invalid argument. Seeding is now applied only after all
  argument validation succeeds, so a call that errors (e.g. an invalid
  `T`, `G`, or `density`) leaves `.Random.seed` untouched.
  ([\#399](https://github.com/gregfaletto/fetwfePackage/issues/399))

## Version 1.56.15

### Bug fixes

- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  /
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  no longer emit a spurious “unit(s) switch from treated back to
  untreated” warning. The check measured only the input data frame’s row
  order (a treated-to-untreated reversal is impossible by construction,
  since the first-treatment period is constant within a unit), so it
  fired falsely on valid time-descending input; it has been removed.
  These converters also now accept a first-treatment period of `Inf` (a
  common never-treated encoding), mapping it to `0` instead of erroring
  with a misleading “Missing values” message.
- The estimator input validator now reports a named, actionable
  violation for a missing (`NA`) value in the response or time column
  (previously an `NA` response surfaced as a bare internal
  `all(!is.na(data)) is not TRUE`), and for a mixed-`NA` `indep_counts`
  vector (previously “missing value where TRUE/FALSE needed”).
  ([\#397](https://github.com/gregfaletto/fetwfePackage/issues/397))

## Version 1.56.14

### Bug fixes

- [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now report an informative error when the design is rank-deficient for
  a reason other than a small cohort (e.g. perfectly collinear
  covariates, where [`lm()`](https://rdrr.io/r/stats/lm.html) returns
  `NA` for the aliased column), instead of the opaque
  `all(!is.na(beta_hat_slopes)) is not TRUE` assertion. The message
  names the cause and points to dropping the redundant covariate(s) or
  setting `add_ridge = TRUE`.
- [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  no longer refuses fits with fewer than `d + 1` units in some cohort.
  That `d + 1`-per-cohort rank condition is a requirement of the full
  ETWFE design (its cohort-by-covariate interaction blocks), not of the
  collapsed design
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  fits, so small-cohort covariate fits — a core
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  use case (e.g. single-state cohorts) — now succeed, with valid
  standard errors where the collapsed design is full rank. The gate is
  retained for
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  whose full design genuinely needs it.
  ([\#395](https://github.com/gregfaletto/fetwfePackage/issues/395))

## Version 1.56.13

### Bug fixes

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html) now
  reject an invalid `alpha` (outside `(0, 1)`, `NA`, or non-scalar)
  instead of silently returning inverted confidence intervals
  (`qnorm(1 - alpha/2)` is negative once `alpha >= 1`). A shared
  internal guard now backs every confidence-interval accessor
  ([`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md),
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  and [`plot()`](https://rdrr.io/r/graphics/plot.default.html)), so they
  all reject a bad `alpha` with the same message.
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  likewise now validates its `riesz_max_iter` / `riesz_tol` nodewise
  controls, matching
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md).
- `plot(type = "catt")` now orders the cohort axis numerically rather
  than alphabetically. Previously, for panels whose adoption times cross
  a digit-width boundary, cohorts `2, 3, ..., 10, 11` rendered in string
  order (`10, 11, 2, ...`).
  ([\#396](https://github.com/gregfaletto/fetwfePackage/issues/396))

## Version 1.56.12

### Bug fixes

- [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  gained a `distribution` argument (default `"gaussian"`) so the
  propensity-weighted ground truth (`att_true`, `cohort_weights`, and
  `actual_event_time_tes`) integrates `E[pi_g(X)]` over the covariate
  distribution the panel was actually simulated from. Previously the
  integration was always over a Gaussian X, so a
  `simulateData(distribution = "uniform")` panel with
  covariate-dependent cohort assignment reported a truth integrated over
  the wrong distribution (an ~0.7% ATT gap in that cell). Pass the same
  `distribution` to
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  that you passed to
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md);
  the default preserves the previous (Gaussian) output for every
  existing call.
  ([\#398](https://github.com/gregfaletto/fetwfePackage/issues/398))

## Version 1.56.11

### Bug fixes

- `genFullInvFusionTransformMat()` — the standalone full inverse-fusion
  basis matrix — built its three covariate-interaction blocks (cohort x
  X, time x X, treatment x X) with the wrong Kronecker order
  (feature-major `I_d (x) block` instead of the package’s level-major
  `block (x) I_d`), so it disagreed with the authoritative
  `untransformCoefImproved()` for `d >= 2`. The only estimator path that
  consumes this builder is the ridge augmentation, so
  **`fetwfe(add_ridge = TRUE)` with `d >= 2` covariates** was penalizing
  a coordinate-permuted coefficient vector rather than the documented
  untransformed coefficients. Fixed; affected fits shift by a small
  numeric amount (~`1e-7` at the default `lambda_ridge`, growing with
  `lambda_ridge`). `add_ridge = FALSE` fits,
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md),
  and the simultaneous-band paths are byte-identical.
  ([\#394](https://github.com/gregfaletto/fetwfePackage/issues/394))

## Version 1.56.10

### Bug fixes

- `simultaneousCIs(method = "bootstrap")` now floors the `K >= 2` sup-t
  critical value **and** its dual single-step max-T adjusted p-value at
  the pointwise Gaussian value (`qnorm(1 - alpha/2)` and
  `2 * pnorm(-|t|)`). Under strong cross-effect correlation the raw
  Monte-Carlo estimate of either could dip below the pointwise value,
  returning a “simultaneous” band strictly inside its own pointwise band
  (or an adjusted p-value smaller than the pointwise p) —
  anti-conservative in the one quantity a simultaneous band exists to
  guarantee. Flooring both restores “simultaneous never narrower / more
  significant than pointwise” and keeps the band / adjusted-p duality
  exact. Mirrors the scalar wild-bootstrap floor
  ([\#363](https://github.com/gregfaletto/fetwfePackage/issues/363)) and
  the `K <= 1` branch.
  ([\#393](https://github.com/gregfaletto/fetwfePackage/issues/393))

## Version 1.56.9

### Internal

- Folded the previously-triplicated event-time point-estimate
  aggregation (`tau_E(e) = sum_{g in V_e} w_g * cell(g, e)`) into the
  shared internal helper `.true_event_time_effects()`;
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  for `fetwfe`, `etwfe`, and `betwfe` now computes its point estimates
  through that single source
  ([\#389](https://github.com/gregfaletto/fetwfePackage/issues/389)).
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  output is byte-identical to before. Because the helper adopts the
  estimator loops’ exact summation form,
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)’s
  `actual_event_time_tes` may differ from prior versions by a
  floating-point rounding step (a small multiple of `1e-16`, i.e. a few
  ULP) on some data-generating processes.

## Version 1.56.8

### Documentation

- The high-dimensional (`p >= NT`) simultaneous confidence band from
  `simultaneousCIs(method = "bootstrap")` is no longer flagged
  **experimental**. Theorem `debiased.highdim.joint.thm` (the
  desparsified sup-t band) is now validated near-nominally in simulation
  — family-wise coverage approximately 0.92 over the event-study family
  (`K = 7`) at the `p >= NT` anchor of Faletto (2025), tighter than
  Bonferroni — the band sibling of the scalar
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  result. The band documentation, the high-dimensional print banner (its
  band variant), the bootstrap warnings, and the vignettes are updated
  to cite the theorem and validated coverage. The
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fallback-band under-coverage warning, `se_type = "cluster"`, the
  per-fit nodewise-direction feasibility diagnostics, and the sparsity /
  restricted-eigenvalue assumptions are unchanged.
- Documented the high-dimensional band routing: at `p >= NT` the valid
  simultaneous band is `simultaneousCIs(method = "bootstrap")`; the
  analytic default (and `eventStudy(ci_type = "simultaneous")`) return
  the post-selection band on the selected support, which under-covers,
  and a `gls = FALSE` fit has no analytic band. Completes
  [\#388](https://github.com/gregfaletto/fetwfePackage/issues/388).

## Version 1.56.7

### Minor enhancements

- [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  now returns `actual_event_time_tes`, the true treatment effect at each
  event time (periods since adoption), alongside the existing per-cohort
  `actual_cohort_tes`. It is the cohort-probability-weighted aggregation
  of the true per-`(g, t)` cell effects — the same estimand
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  targets on a fitted panel — giving simulation studies that validate
  the event-study family a canonical truth to compare against.
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) on the returned
  object display the new event-time block.

## Version 1.56.6

### Documentation

- The high-dimensional (`p >= NT`)
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  overall-ATT interval is no longer flagged **experimental**. It is now
  backed by a stated theorem (the desparsified high-dimensional
  debiased-ATT result, `debiased.highdim.thm`), and its coverage is
  validated near-nominally in simulation (approximately 0.94 at the
  `p >= NT` anchor of Faletto 2025), robust across the nodewise penalty
  scales studied. The
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  documentation, the shared high-dimensional print banner (its interval
  variant), and the high-dimensional vignette are updated accordingly.
- The **family-wise simultaneous bands** at `p >= NT`
  ([`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md))
  remain flagged experimental: the joint-band extension
  (`debiased.highdim.joint.thm`) is stated but its coverage is not
  itself simulation-validated. The
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  `p >= NT` fallback-band under-coverage warning and the per-fit
  nodewise-direction diagnostics are unchanged.

## Version 1.56.5

### Documentation

- Split the long inference vignette into three focused vignettes, one
  topic each:
  [`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md)
  (standard errors and the variance decomposition, including the
  `se_type` options),
  [`vignette("simultaneous_cis_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/simultaneous_cis_vignette.md)
  (family-wise simultaneous confidence bands and the
  selection-consistency zero-effect test), and
  `vignette("high_dimensional_vignette")` (the high-dimensional
  `p >= NT` debiased path of
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)).
  The prose and code are unchanged apart from the conservative-SE trim
  below; internal cross-references now link across the three vignettes.
- Trimmed the `se_type = "conservative"` treatment in the
  standard-errors vignette from a standalone section with a worked
  example down to a short note. The conservative Cauchy-Schwarz SE is an
  opt-in fallback for propensity-score estimators that violate
  assumption (Psi-IF); the package ships none such (its default
  cohort-sample-proportions weights satisfy (Psi-IF)), so under the
  default estimator there is no practical reason to set it. The
  `se_type = "conservative"` option itself and its documentation on the
  estimator help pages are unchanged.

## Version 1.56.4

### Bug fixes

- **`debiasedATT(lambda_c = "cv")` can no longer hang on adversarial
  high-dimensional draws
  ([\#384](https://github.com/gregfaletto/fetwfePackage/issues/384)).**
  In the `p >= NT` regime the cross-validation over `lambda_c` could
  burn unbounded wall-time (observed: ~16 h at 100% CPU on a single fit)
  because the per-solve iteration cap did not bound the CV grid x folds.
  The CV now (1) caps the fold solves at their own budget
  (`min(riesz_max_iter, 5000)`) — they only rank candidates, while the
  final deployed solve keeps the full `riesz_max_iter` — and **bails** a
  grid point whose fold solve fails to converge; (2) builds each fold’s
  train/test Gram once instead of once per grid point; and (3) accepts
  an opt-in `cv_time_budget` (seconds; default `Inf`) wall-clock
  backstop that falls back to the theory scale with a warning. Selection
  is **byte-identical for normal fits** (the fold cap is a no-op at the
  default `riesz_max_iter`) and stays deterministic / reproducible
  unless a finite `cv_time_budget` fires. The same fix applies to the
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  high-dimensional band, which shares this cross-validation.

## Version 1.56.3

- Scoped the high-dimensional (`p >= NT`) coverage / theory
  documentation to what is currently established
  ([\#364](https://github.com/gregfaletto/fetwfePackage/issues/364)).
  Forward-references to the not-yet-public high-dimensional theorem
  (“Theorem 6.6” / `debiased.highdim.thm`) are softened to a neutral
  description of the desparsified high-dimensional FETWFE theory pending
  the paper revision. The `p >= NT` print banner (shared by
  `print.debiased_att` and `print.simultaneous_cis`) no longer claims
  coverage validation unconditionally: it now references the overall-ATT
  coverage validated with the **CV-selected** penalty and flags that
  (for band objects) the family-wise coverage is not itself
  simulation-validated and (for the scalar interval) coverage at other
  penalties is not separately validated. The inference vignette’s
  high-dimensional example now uses the validated `lambda_c = "cv"`
  penalty rather than the default fixed `1.0`.

## Version 1.56.2

- Renamed
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)’s
  bootstrap-CI argument from `se_method` to `method` (and its
  non-default value from `"wild_bootstrap"` to `"bootstrap"`) to match
  the sibling
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  whose argument is also `method` with values `"analytic"` /
  `"bootstrap"`. This resolves the naming inconsistency between the two
  inference functions before the 2.x release; `se_method` never appeared
  in a CRAN release
  ([\#365](https://github.com/gregfaletto/fetwfePackage/issues/365)).

## Version 1.56.1

- Renamed the introductory vignette from `vignette.Rmd` to `fetwfe.Rmd`
  so it is featured as the “Get started” page on the package website
  ([\#283](https://github.com/gregfaletto/fetwfePackage/issues/283),
  [\#371](https://github.com/gregfaletto/fetwfePackage/issues/371)). It
  is now accessed with
  [`vignette("fetwfe")`](https://gregfaletto.github.io/fetwfePackage/articles/fetwfe.md)
  rather than `vignette("vignette")`; the content is unchanged.

## Version 1.56.0

### Bug fixes

- **Corrected the `debiasedATT(se_method = "wild_bootstrap")`
  few-clusters framing
  ([\#363](https://github.com/gregfaletto/fetwfePackage/issues/363)).**
  The wild bootstrap added in 1.55.0 was documented as a few-clusters
  correction that widens the interval, but as an *unrestricted,
  no-refit* score / influence-function bootstrap it does the opposite:
  under heterogeneous cluster influence its self-normalized critical
  value falls *below* the Gaussian quantile, narrowing the interval
  (mildly anti-conservative) in exactly the small-`N` regime it was
  meant to help. The critical value is now **floored at
  `qnorm(1 - alpha/2)`**, so the interval is never narrower than the
  analytic Wald interval, and the documentation is reframed: it is an
  asymptotically-valid alternative reference distribution that only
  *widens* the interval (under near-homogeneous cluster influence),
  **not** a few-clusters remedy. A genuine few-clusters correction (a
  restricted wild-cluster bootstrap-t or a CR2-type analytic adjustment)
  is tracked as future work
  ([\#361](https://github.com/gregfaletto/fetwfePackage/issues/361)).
  Affects only `se_method = "wild_bootstrap"` (which never appeared in a
  CRAN release); the default analytic path is unchanged.

## Version 1.55.0

### New features

- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  gains a **wild cluster bootstrap** confidence interval for the overall
  ATT via the new `se_method = "wild_bootstrap"` argument (with `B`,
  `seed`, and `multiplier`). It was introduced as a few-clusters
  correction for the analytic two-channel sandwich SE (**reframed in
  1.56.0** — it is *not* a few-clusters remedy). A studentized score /
  influence-function bootstrap re-signs the per-unit influence summands
  (no refit per replicate), so the point estimate and the reported `se`
  are unchanged and only the interval’s critical value changes. The
  default `se_method = "analytic"` is unchanged; the new path is not
  supported for `indep_counts` (two-sample) fits. Implements the
  deferred small-`N` half of
  [\#307](https://github.com/gregfaletto/fetwfePackage/issues/307)
  ([\#360](https://github.com/gregfaletto/fetwfePackage/issues/360)).
- Adds the **Webb (2013) six-point** multiplier (`multiplier = "webb"`)
  to the bootstrap machinery, available to both
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)’s
  wild bootstrap and `simultaneousCIs(method = "bootstrap")`. It is the
  **default** for
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)’s
  wild bootstrap, because it varies the studentization denominator
  (`"rademacher"`’s is constant).
- `simultaneousCIs(method = "bootstrap")` and
  `debiasedATT(se_method = "wild_bootstrap")` now share their `B` /
  `seed` validation; a non-integer `seed` (previously truncated silently
  by [`set.seed()`](https://rdrr.io/r/base/Random.html)) is now rejected
  with a clear message.

## Version 1.54.0

### Improvements

- The simulation vignette now documents the **targeted-sparsity**
  coefficient mode (`genCoefs(n_signal_cohorts = ...)` /
  `treat_base_levels`, added in 1.48.0): a new section explaining how it
  builds a sparse, non-degenerate, heterogeneous high-dimensional
  (`p >= NT`) truth that the default uniform `density` placement cannot,
  with a worked example
  ([\#353](https://github.com/gregfaletto/fetwfePackage/issues/353)
  follow-up).

## Version 1.53.0

### Improvements

- The inference vignette now documents **high-dimensional (`p >= NT`)
  debiased inference**: a new section with a worked
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  /
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  example on a `p > NT` panel, the feasibility / `lambda_c` diagnostics
  to inspect, and the high-dimensional coverage result from
  `gregfaletto/fetwfe#88` (debiased ~93% vs fused ~77% at the studied
  anchor). Closes the last major post-1.10.0 vignette gap
  ([\#353](https://github.com/gregfaletto/fetwfePackage/issues/353)).

## Version 1.52.0

### Improvements

- Updated the high-dimensional (`p >= NT`) debiased-inference caveats in
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  /
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  (their roxygen and the print diagnostics) to reflect the completed
  coverage study (`gregfaletto/fetwfe#88`): the overall-ATT coverage is
  now validated near-nominally at the studied `p >= NT` anchor of
  Faletto (2025), rather than “not yet simulation-validated.” The path
  is still flagged **experimental** outside that regime. No code or
  numeric change
  ([\#352](https://github.com/gregfaletto/fetwfePackage/issues/352)).

## Version 1.51.0

### Bug fixes

- High-dimensional nodewise debiasing: the KKT feasibility check no
  longer reuses the coordinate-descent convergence tolerance
  (`riesz_tol`, `1e-9`) as its feasibility slack, which sat below solver
  precision and so spuriously flagged legitimately-binding nodewise
  directions as infeasible. The slack is now a fixed `1e-6` relative
  tolerance (`.riesz_feasible()`), fixing over-pessimistic
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  /
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  feasibility warnings and the high-dim print diagnostics’
  under-reported “KKT-feasible” counts. Surfaced by the `p > NT`
  coverage study (`gregfaletto/fetwfe#88`)
  ([\#351](https://github.com/gregfaletto/fetwfePackage/issues/351)).
- As part of the same fix, `lambda_c = "cv"` may now select a slightly
  smaller penalty constant for fits sitting exactly at the feasibility
  edge (a genuinely-feasible grid point previously excluded by round-off
  can now win). Default `lambda_c = 1.0` fits – which never invoke the
  CV feasibility gate – are unchanged
  ([\#351](https://github.com/gregfaletto/fetwfePackage/issues/351)).

## Version 1.50.0

### Improvements

- The
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  [`print()`](https://rdrr.io/r/base/print.html),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) S3 methods
  now carry full roxygen documentation, so
  [`?print.simultaneous_cis`](https://gregfaletto.github.io/fetwfePackage/reference/print.simultaneous_cis.md)
  (and the `tidy` / `plot` equivalents) open help pages, matching the
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  method docs
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).
- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  gained a `default` method that errors with the offending class name
  when called on an unsupported object, rather than R’s generic “no
  applicable method” message
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).
- [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  now name the offending class (and use `call. = FALSE`) when passed a
  non-`FETWFE_coefs` object, matching the other accessors’ error style
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).
- [`debiasedATTWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATTWithSimulatedData.md)
  now defaults `alpha = NULL`, inheriting the fit’s confidence level,
  consistent with every other accessor (the returned values are
  unchanged, since the wrapped fit always uses the default `alpha`)
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).
- The [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  methods now validate `conf.level` with an actionable message instead
  of an opaque [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html)
  failure
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).

### Internal

- Documentation and hygiene cleanup from the 2026-06-27 periodic review:
  renamed the `lambda_node_default()` `c` argument to `const` (it no
  longer shadows [`base::c`](https://rdrr.io/r/base/c.html)), removed
  two no-op self-referential `@inheritParams` tags, corrected an
  over-stated comment on the
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  targeted-sparsity non-degeneracy guards, and fixed two stale
  references to the defunct `genRandomData()` (now
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md))
  in the
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  documentation and a code comment. No change to estimates, standard
  errors, or returned values
  ([\#342](https://github.com/gregfaletto/fetwfePackage/issues/342)).

## Version 1.49.0

### Bug fixes

- [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md):
  fixed an off-by-one in the internal collapse of the treatment-effect
  columns (`.collapse_design_for_twfe_covs()`). The pre-collapse
  extraction began one column too low — it summed a
  covariate-interaction column into the per-cohort treatment block and
  dropped the last treatment column — and now uses the validated
  `getTreatInds()` indices (the same ones the
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  path uses). As a result,
  **[`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  output changes versus `<= 1.48.0`**. This is a correction, but anyone
  reproducing the `twfeCovs` benchmark from the Faletto (2025)
  simulation studies should note that those numbers will differ. No
  other estimator
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
  is affected — none uses this collapse
  ([\#339](https://github.com/gregfaletto/fetwfePackage/issues/339)).

## Version 1.48.0

### Improvements

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  /
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  gain a **targeted-sparsity mode** via two new (mutually exclusive)
  arguments, `n_signal_cohorts` and `treat_base_levels`. It places a
  small, controllable, **heterogeneous** treatment-effect signal on the
  per-cohort fused base levels (with the covariate / interaction block
  left at zero), producing a coefficient vector that is simultaneously
  sparse (`||theta||_0` equal to the signal count) and non-degenerate
  (overall ATT `!= 0` and positive cohort-weight variance `V2 > 0`).
  This is the data-generating process the high-dimensional (`p >= NT`)
  desparsified / nodewise debiased-ATT coverage study needs — which the
  default uniform-`density` placement cannot produce, because at
  `p >> num_treats` it almost never lands signal on the tiny
  treatment-effect coordinate block
  ([\#332](https://github.com/gregfaletto/fetwfePackage/issues/332)).
  The default uniform-`density` behavior (both new arguments `NULL`) is
  unchanged and byte-identical. `n_signal_cohorts = k` is the count
  convenience (a deterministic staircase on `k` cohorts);
  `treat_base_levels` gives explicit per-cohort fused base levels.
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  /
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  consume the result unchanged.

## Version 1.47.0

### Improvements

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  now names the offending class when called on an unsupported object
  (e.g. `Got class: lm`), matching
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)’s
  error and making misuse easier to debug
  ([\#325](https://github.com/gregfaletto/fetwfePackage/issues/325)).

### Internal

- Cleanup batch from the 2026-06-19 periodic review
  ([\#325](https://github.com/gregfaletto/fetwfePackage/issues/325)):
  corrected stale paper cross-references in the ATT-variance machinery
  (the estimated-propensity variance term now points to Theorem 6.4(b) /
  eq. `v.n.r.t.att.rand`, and the cohort-share Jacobian to the proof of
  Theorem 6.1 — both verified against `paper_arxiv.tex`); de-duplicated
  the `in_sample_counts` named/unique validation into a single helper;
  removed two dead commented-out parameters; and documented the
  `riesz_lasso` feasibility-certificate and bootstrap degeneracy
  semantics to prevent future mis-“fixes”. No change to estimates,
  standard errors, or returned values.

## Version 1.46.0

### Improvements

- [`print()`](https://rdrr.io/r/base/print.html) on a
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  result now surfaces the **high-dimensional (`p >= NT`)
  desparsified-band diagnostics** the documentation tells users to
  inspect: the experimental caveat, the resolved nodewise penalty
  (`lambda_c` / `lambda_node`), and the per-effect KKT feasibility and
  convergence summary (plus the event-study propensity channel when
  present). The fixed-`p` print is unchanged
  ([\#326](https://github.com/gregfaletto/fetwfePackage/issues/326)).
- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now returns a lightweight S3 object of class `"debiased_att"` with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  methods (the [`print()`](https://rdrr.io/r/base/print.html) shares the
  same high-dim diagnostics). The returned list’s contents and names are
  unchanged, so existing `$`-accessor code is unaffected
  ([\#326](https://github.com/gregfaletto/fetwfePackage/issues/326)).

## Version 1.45.0

### Bug fixes

- `simultaneousCIs(method = "bootstrap", lambda_c = "cv")` now selects
  its nodewise penalty constant on the correct overall-ATT direction
  under **scattered (non-consecutive) cohort adoption**. The
  cross-validation direction `a_att` was built with hard-coded
  consecutive-adoption per-cohort sizes `(T - 1):(T - G)`, which under
  scattered offsets both mis-weight and overrun the treatment-effect
  index, so the band cross-validated a different penalty constant than
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  — silently breaking the documented “one `lambda_c` for the point
  estimate and the band” guarantee (the band center no longer equaled
  `debiasedATT()$att`). It now uses the offset-resolved sizes
  `diff(c(first_inds, num_treats + 1L))`, matching
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md).
  Consecutive adoption (the common case) and the default
  `lambda_c = 1.0` are byte-identical; this only affected the
  experimental `lambda_c = "cv"` path on scattered data
  ([\#323](https://github.com/gregfaletto/fetwfePackage/issues/323)).

## Version 1.44.0

### Bug fixes

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now **inherits the fit’s `alpha`** when `alpha` is not supplied (the
  default is now `alpha = NULL`), matching
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and every other accessor. Previously it hard-coded `alpha = 0.05`, so
  a fit built at a non-default level (e.g. `fetwfe(..., alpha = 0.10)`)
  displayed 90% simultaneous `catt_df` bands while
  `simultaneousCIs(fit)` silently returned 95% bands — breaking the
  documented identity that the displayed bounds are the
  `simultaneousCIs(fit, family = …)` bounds. Passing an explicit `alpha`
  still overrides, and default (`alpha = 0.05`) fits are unaffected
  ([\#324](https://github.com/gregfaletto/fetwfePackage/issues/324)).
  **Behavior change on upgrade:** if you called
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  (or read its bands) on a fit built at a non-default `alpha` *without*
  passing an explicit `alpha`, the returned bounds now use the fit’s
  level rather than `0.05`, so their widths will shift — pass
  `alpha = 0.05` explicitly to reproduce the pre-1.44.0 output.

## Version 1.43.0

### Improvements

- `simultaneousCIs(method = "bootstrap")` now emits a
  [`warning()`](https://rdrr.io/r/base/warning.html) when called on a
  **non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  high-dimensional (`p >= NT`) fit**
  (e.g. [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)).
  Such a fit has no desparsified (Theorem 6.6) band, so the call falls
  back to the post-selection fixed-`p` selected-support band (a band,
  not an error, preserving
  [\#305](https://github.com/gregfaletto/fetwfePackage/issues/305)) –
  but a coverage study
  ([\#308](https://github.com/gregfaletto/fetwfePackage/issues/308))
  shows that fallback band substantially **under-covers** in the
  `p >= NT` regime, *even when the selected support is low-dimensional*:
  the bridge shrinks the band center toward zero and the post-selection
  standard error understates sampling variability. The warning flags the
  result as unreliable and points to using a
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit for valid high-dimensional simultaneous bands. The `@param method`
  documentation and the inference vignette are corrected accordingly
  (the previous claim that the fallback band is “valid when its selected
  support is low-dimensional” is empirically falsified)
  ([\#308](https://github.com/gregfaletto/fetwfePackage/issues/308)).

## Version 1.42.0

### Bug fixes

- `simultaneousCIs(method = "bootstrap")` no longer returns a degenerate
  all-zero band in the high-dimensional (`p >= NT`) regime when the
  bridge penalty zeroes every treatment effect
  ([\#304](https://github.com/gregfaletto/fetwfePackage/issues/304)).
  There the **debiased** band center (the Theorem 6.6 desparsified
  construction) is generally non-zero and informative, so the all-zero
  early-exit is now bypassed for the high-dim fetwfe bootstrap path,
  which falls through to the desparsified band (it re-fits its own q=1
  nuisance and builds the directions from the full design, both
  selection-independent). Fixed-p fits (where an all-zero bridge
  genuinely means a zero estimate), `method = "analytic"`, and
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits still return the degenerate band.
- The “no treatment features selected” early-exit now reports
  `calc_ses = (q < 1) && gls`, matching the normal path (previously
  `q < 1` alone). So a `gls = FALSE` fit whose bridge zeroes all
  treatment effects correctly reports `calc_ses = FALSE` with `NA`
  standard errors, and `simultaneousCIs(method = "analytic")` /
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)-style
  gating treat it consistently (previously it wrongly reported
  `calc_ses = TRUE` and bypassed the `gls = FALSE` SE gate).

## Version 1.41.0

### Bug fixes

- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now supports fits with **non-consecutive (scattered-cohort) adoption**
  – adoption times with gaps,
  e.g. [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  ([\#318](https://github.com/gregfaletto/fetwfePackage/issues/318)).
  Its overall-ATT weight vector was built under a consecutive-cohort
  assumption (`getFirstInds()` + `sizes <- (T - 1):(T - G)`), so a
  scattered fit mis-assigned the treatment cells to cohorts and tripped
  the ATT-identity guard. It now resolves the *actual* adoption offsets
  via the same offset dispatcher the disaggregated functions
  (`event_study()`,
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md))
  already use (v1.13.3,
  [\#174](https://github.com/gregfaletto/fetwfePackage/issues/174)), so
  the identity holds for scattered cohorts in **both** the fixed-p and
  high-dimensional regimes. Consecutive-cohort fits are byte-identical
  (the resolver returns the same offsets, and the block sizes reduce to
  `(T - 1):(T - G)`). This was the gap behind the scattered-cohort notes
  in [\#316](https://github.com/gregfaletto/fetwfePackage/issues/316) /
  [\#317](https://github.com/gregfaletto/fetwfePackage/issues/317) and
  unblocks the divorce high-dimensional application.

## Version 1.40.0

### New features

- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now produces its Omega-free cluster-robust standard error for
  **`gls = FALSE` fixed-p (`p < NT`) fits** (`calc_ses = FALSE`), the
  fixed-p analog of the high-dimensional path
  [\#307](https://github.com/gregfaletto/fetwfePackage/issues/307)
  already supported. Such fits previously errored. The regression
  channel is the exact-inverse OLS direction with the unit-clustered
  residual sandwich, and the cohort-weight channel falls back to the
  propensity-only plug-in (`.plugin_v2`); both are `sig_eps_sq`-free, so
  no GLS whitening is needed (paper Decision D1). This unblocks (1) the
  boundary band `N(T-1) <= p < NT`, where REML cannot fit (`gls = TRUE`
  is infeasible) but `gls = FALSE` can, and (2) a
  within-unit-dependence-robust fixed-p SE generally. A GLS-whitened
  `q >= 1` fit still errors (no validated debiased SE); an un-whitened
  fit is accepted for any `q` (the SE is q-independent). The fixed-p
  `gls = FALSE` SE is valid (not experimental); see also
  [\#313](https://github.com/gregfaletto/fetwfePackage/issues/313) for
  the simultaneous-band analog.

## Version 1.39.0

### New features

- `simultaneousCIs(method = "bootstrap")` now accepts a **`gls = FALSE`
  high-dimensional (`p >= NT`) fetwfe fit** (`calc_ses = FALSE`),
  producing cluster-robust simultaneous bands for the `event_study` /
  `cohort` / `all_post_treatment` / `custom` families without GLS
  whitening
  ([\#313](https://github.com/gregfaletto/fetwfePackage/issues/313)).
  This is the band analog of
  [\#307](https://github.com/gregfaletto/fetwfePackage/issues/307)’s
  Omega-free
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  SE: the high-dimensional bootstrap variance is the empirical per-unit
  influence function (cluster-robust by construction) and the band
  center is the same desparsified Theorem-6.6 estimate, so neither GLS
  whitening nor `sig_eps_sq` is needed; the band center still matches
  `debiasedATT()$att` on the overall-ATT contrast. Previously such a fit
  errored at the `calc_ses = FALSE` gate. `method = "analytic"` still
  requires valid analytic SEs (a `q < 1`, `gls = TRUE`, rank-satisfied
  fit); the fixed-`p` (`p < NT`) `gls = FALSE` band remains a planned
  follow-up
  ([\#312](https://github.com/gregfaletto/fetwfePackage/issues/312)),
  and the `p >= NT` path stays experimental (coverage validation under
  [\#295](https://github.com/gregfaletto/fetwfePackage/issues/295)).

## Version 1.38.0

### Bug fixes

- `simultaneousCIs(family = "event_study", method = "bootstrap")` now
  **desparsifies the propensity (cohort-weight) variance channel**
  `F_pi` in the high-dimensional (`p >= NT`) regime
  ([\#309](https://github.com/gregfaletto/fetwfePackage/issues/309)).
  Previously the band *center* was debiased (Theorem 6.6) but `F_pi`
  (the `Sigma_2` term) was still built from the **post-selection**
  effects, so a cohort the bridge zeroed contributed `0` to the
  cohort-weight variance while the debiased center counted its non-zero
  value – a center/variance inconsistency that under-covered in the
  heterogeneous-cohort regime (a large zeroed `tau_g` with non-trivial
  cohort-weight uncertainty). `F_pi` is now built from the **debiased
  per-cohort-time effects**, computed with the same q=1 fused-lasso
  nuisance, residuals, and Gram the band center uses (the per-cell
  nodewise `riesz_lasso` directions are themselves new – the center uses
  one pooled direction per effect), so center and `Sigma_2` are
  consistent at leading order. Fixed-`p` fits are unaffected (their
  selected estimate is unbiased by selection consistency, so the
  post-selection construction is byte-identical to before). The
  `p >= NT` `event_study` path remains experimental (coverage validation
  under [\#295](https://github.com/gregfaletto/fetwfePackage/issues/295)
  / paper-side `gregfaletto/fetwfe#88`).

## Version 1.37.0

### New features

- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  and `simultaneousCIs(method = "bootstrap")` now accept
  `lambda_c = "cv"` in the high-dimensional (`p >= NT`) regime. Instead
  of the fixed theory-scale constant, the leading constant of the
  nodewise penalty
  `lambda_node = lambda_c * max(|a|) * sqrt(log(p) / N)` is selected
  **per fit** by 5-fold cross-validation of the unit-level Riesz loss
  `0.5 v'Sigma v - a'v`, restricted to the grid penalties that remain
  KKT-feasible, falling back to the theory scale `1.0` when none are
  feasible (the desparsified-lasso / auto-DML standard; van de Geer
  2014; Chernozhukov-Newey-Singh 2022). The CV runs on the overall-ATT
  debiasing direction, so one constant serves both the
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  point estimate and every
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  band effect, and is deterministic (folds seeded from the panel
  dimensions, ambient RNG preserved). The returned object reports
  `lambda_c`, `lambda_c_selection` (`"fixed"` or `"cv"`), and (for
  `"cv"`) the `lambda_cv` diagnostics. The default stays the fixed
  `1.0`; the `"cv"` mechanism is **opt-in** pending simulation
  validation of its coverage
  ([\#295](https://github.com/gregfaletto/fetwfePackage/issues/295)).

## Version 1.36.0

### New features

- `fetwfe(gls = FALSE)` skips GLS whitening and variance-component
  estimation, so high-dimensional (`p >= NT`) fits run **without**
  supplied `sig_eps_sq` / `sig_eps_c_sq` (previously a hard error from
  the REML guard `p < N(T - 1)` in `estOmegaSqrtInv()`). Such fits have
  `calc_ses = FALSE` and un-whitened `internal$X_final` /
  `internal$y_final`; the default `gls = TRUE` is unchanged
  ([\#307](https://github.com/gregfaletto/fetwfePackage/issues/307)).
- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now produces its cluster-robust standard error on these un-whitened
  high-dimensional fits, so the `p >= NT` path is usable on **real
  data** (not only supplied-variance simulations). The regression
  channel `var_reg` is the unit-clustered sandwich (robust to
  within-unit dependence); the cohort-weight channel `var_weight` falls
  back to the plug-in `(1/N_tau) sum_g pi_g (catt_g - att)^2` when the
  fit carries no `att_var_2` (byte-identical to `att_var_2` when
  present). Whitening buys efficiency, not validity (paper Decision D1).
  Because the high-dimensional branch re-fits its own nuisance,
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now accepts **any** `p >= NT` fit regardless of `calc_ses` (a
  high-dimensional `q >= 1` fit is now accepted; previously an error).
  The `p >= NT` path remains **experimental** (coverage / `lambda_c` per
  [\#295](https://github.com/gregfaletto/fetwfePackage/issues/295));
  small-cluster applications (few treated units) can under-cover — a
  genuine few-clusters correction (restricted wild-cluster bootstrap-t
  or CR2) is tracked as
  [\#361](https://github.com/gregfaletto/fetwfePackage/issues/361). (The
  `se_method = "wild_bootstrap"` option added later in 1.55.0 is *not*
  that remedy; see 1.56.0.)

## Version 1.35.0

### Changes

- The high-dimensional (`p >= NT`) **debiased nuisance** is now an
  internally-fit **`q = 1` fused lasso**
  (`grpreg::cv.grpreg(penalty = "gBridge", gamma = 1)`, CV-selected
  `lambda`) – the Theorem 6.6 nuisance – rather than the reused `q < 1`
  FETWFE bridge `theta_hat`
  ([\#303](https://github.com/gregfaletto/fetwfePackage/issues/303)).
  The `q < 1` bridge is super-efficient / non-uniform (the wrong rate
  for a uniformly-valid CI); only its `l1` *rate*, which the paper
  establishes for the `q = 1` fused lasso, controls the
  orthogonalization remainder. This changes the debiased **point
  estimate** (and, through the nuisance residuals, its
  regression-channel standard error / band width) returned by
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  and the high-dimensional band centers of
  `simultaneousCIs(method = "bootstrap")` (both move to the `q = 1`
  nuisance consistently, so they remain equal for the matching
  contrast). The *input* fit stays `q < 1` (the cohort-weight variance
  channel `att_var_2` and the `calc_ses` gate are unchanged); fixed-`p`
  (`p < NT`) behavior is unchanged. The `p >= NT` path remains
  **experimental** (coverage not yet simulation-validated; `lambda_c`
  not yet tuned,
  [\#295](https://github.com/gregfaletto/fetwfePackage/issues/295)).

## Version 1.34.0

### New features

- `simultaneousCIs(method = "bootstrap")` now extends the
  high-dimensional (`p >= NT`) **desparsified** path to
  `family = "event_study"` and **debiases the high-dimensional band
  centers**
  ([\#299](https://github.com/gregfaletto/fetwfePackage/issues/299)). A
  high-dim `event_study` fit now uses the full-design `riesz_lasso`
  regression channel together with the per-unit propensity channel
  `F_pi` (the two-channel `Sigma = Sigma_1 + Sigma_2` bootstrap), rather
  than falling back to the fixed-`p` selected-support construction. In
  the high-dimensional regime all bands are now centered on the
  **debiased** estimate (`estimates + colSums(F_reg)/(NT)`, the Theorem
  6.6 correction, equal to
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)’s
  point estimate for the matching contrast) instead of the
  post-selection bridge estimate; this also re-centers the
  high-dimensional `cohort` / `all_post_treatment` / `custom` bands
  added in 1.32.0. The `p >= NT` path remains **experimental** (coverage
  not yet simulation-validated). Fixed-`p` behavior is unchanged.
- In the high-dimensional (`p >= NT`) regime, a
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  fit whose bridge penalty zeroes *every* treatment effect now emits a
  [`warning()`](https://rdrr.io/r/base/warning.html) rather than a
  silent [`message()`](https://rdrr.io/r/base/message.html): an all-zero
  band there is degenerate and does not imply the effects are zero
  (selection is not consistent at `p >= NT`, and the debiased band
  center is bypassed; see
  [\#304](https://github.com/gregfaletto/fetwfePackage/issues/304)).
  Fixed-`p` behavior (a
  [`message()`](https://rdrr.io/r/base/message.html)) is unchanged.
- In the high-dimensional (`p >= NT`) regime,
  `simultaneousCIs(method = "bootstrap")` on a
  non-[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fit
  (e.g. [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
  uses the fixed-`p` selected-support band instead of erroring: the
  full-design desparsified path is
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)-only,
  so a non-fetwfe `p >= NT` fit falls back to the fixed-`p` construction
  (valid when its selected support is low-dimensional). This restores
  the fixed-`p` fallback for the `event_study` family and extends it to
  the regression-channel families (`cohort` / `all_post_treatment` /
  `custom`).

## Version 1.33.0

### New features

- `simultaneousCIs(method = "bootstrap")` now supports
  `family = "event_study"`, completing the multiplier bootstrap’s family
  coverage
  ([\#142](https://github.com/gregfaletto/fetwfePackage/issues/142)).
  The event-study family is the one whose simultaneous-band variance
  carries a non-zero cohort-probability (propensity) term `Sigma_2`, so
  the bootstrap perturbs a per-unit propensity influence function (the
  cohort-sample-proportion summand `xi_i = e_{W_i} - pi_hat`,
  `pi_hat_g = N_g / N`) with its **own independent** multiplier stream
  alongside the regression channel – a two-channel bootstrap matching
  the analytic `Sigma = Sigma_1 + Sigma_2` (paper Theorem C.1 Step 5
  shows the two channels are asymptotically uncorrelated, so their
  variances add with no cross-term). On a `se_type = "cluster"` fit the
  event-study bootstrap per-effect standard errors equal the analytic
  ones to machine precision. The fixed-`p` selected-support construction
  is used (including for high-dimensional `p >= NT` fits whose selected
  support is low-dimensional); the high-dimensional desparsified
  event-study combination remains a planned follow-up.

## Version 1.32.0

### New features

- The
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  multiplier bootstrap (`method = "bootstrap"`, added in 1.31.0) now
  extends to the **high-dimensional (`p >= NT`) regime**, where the
  analytic Gram inverse need not exist so there is no analytic sup-t
  band. There the bootstrap builds each effect’s debiasing direction by
  the full-design **desparsified (nodewise / `riesz_lasso`)
  construction** of
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  ([\#31](https://github.com/gregfaletto/fetwfePackage/issues/31), paper
  Theorem 6.6), generalized to the effect family – uniformly valid,
  **not** post-selection. It returns per-effect `feasibility` /
  `converged` / `lambda_node` diagnostics and a `regime` field. The path
  is **experimental**
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  fits only; its finite-sample coverage is not yet simulation-
  validated). The penalty constant `lambda_c` defaults to the theory
  scale `1.0`, which keeps the nodewise directions feasible; smaller
  values can leave them infeasible, in which case a warning fires and
  the affected bands are unreliable. New arguments `lambda_c` /
  `riesz_max_iter` / `riesz_tol` control the solver (ignored when
  `p < NT`). The simulator can now generate the `p > NT` panels needed
  to exercise this path (see 1.30.0 /
  [\#293](https://github.com/gregfaletto/fetwfePackage/issues/293)).
  `event_study` and the fixed-`p` path are unchanged
  ([\#142](https://github.com/gregfaletto/fetwfePackage/issues/142)).

## Version 1.31.0

### New features

- [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  gains a **multiplier-bootstrap** method (`method = "bootstrap"`), the
  Chernozhukov-Chetverikov-Kato (2013) sup-t bootstrap, as an
  alternative to the default analytic
  [`mvtnorm::qmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/qmvnorm.html)
  critical value (`method = "analytic"`, unchanged and still the
  default). It perturbs the per-unit influence functions with random
  multipliers (`multiplier = "rademacher"` or `"mammen"`, `B`
  replicates, optional `seed`) and reads the simultaneous critical value
  off the bootstrap distribution. The two methods are asymptotically
  equivalent; the bootstrap scales better to large effect families
  (where `qmvnorm` strains) and is heteroskedasticity/cluster-robust by
  construction. The per-unit influence matrix `F` reproduces the
  cluster-robust joint covariance (`crossprod(F) / (NT)^2` equals it up
  to the `N/(N-1)` finite-sample factor), so on a `se_type = "cluster"`
  fit the bootstrap per-effect standard errors match the analytic ones
  exactly. This release covers `family = "cohort"`,
  `"all_post_treatment"`, and `"custom"`; `"event_study"` (whose
  cohort-probability variance term needs a per-unit propensity influence
  function) and the high-dimensional `p >= NT` regime are planned
  follow-ups
  ([\#142](https://github.com/gregfaletto/fetwfePackage/issues/142)).

## Version 1.30.0

### Improvements

- [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  /
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  can now generate **high-dimensional (`p > NT`) panels**. Previously
  `genCohortTimeFE()` enforced `N >= (G + 1) * (d + 1)`
  **unconditionally** (every cohort needed at least `d + 1` units),
  which structurally confined the generator to the `p < NT` regime. That
  stricter bound is now gated behind `guarantee_rank_condition`
  (consistent with every other rank guard in the generator); with the
  default `guarantee_rank_condition = FALSE` only `>= 1` unit per cohort
  is required, so small cohorts – and therefore `p > NT` designs – are
  reachable. This lets the high-dimensional
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  path (added in 1.29.0) be exercised on synthetic `p > NT` data with a
  known data-generating coefficient vector (for coverage studies of the
  method; recovering the truth requires an adequate number of units).
  Generation with `N >= (G + 1) * (d + 1)` is unchanged, and
  `guarantee_rank_condition = TRUE` still enforces the full-rank bound
  ([\#293](https://github.com/gregfaletto/fetwfePackage/issues/293)).

## Version 1.29.0

### New features

- [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  now also supports **high-dimensional (`p >= NT`)** fits, where the
  unrestricted ETWFE is infeasible and the fixed-`p` exact-inverse
  debiasing direction is invalid. In that regime the debiasing direction
  is instead the **nodewise (desparsified-lasso) relaxed inverse** of
  the design Gram (paper Theorem 6.6, `debiased.highdim.thm`). It is the
  *same* estimator and standard error as the fixed-`p` case — only the
  construction of the debiasing direction `v` changes — so existing
  `p < NT` results are unchanged (byte-identical). The `p >= NT` error
  introduced in 1.28.0 is lifted. New arguments `lambda_c`,
  `riesz_max_iter`, and `riesz_tol` control the nodewise solver (ignored
  when `p < NT`), and for `p >= NT` fits the returned list gains
  `feasibility`, `converged`, and `lambda_node` diagnostics. The
  high-dimensional path is **experimental**: its finite-sample coverage
  is not yet validated by simulation and the penalty constant `lambda_c`
  is not yet tuned — inspect the returned diagnostics and treat
  `lambda_c` as a tunable knob
  ([\#31](https://github.com/gregfaletto/fetwfePackage/issues/31)).

## Version 1.28.0

### New features

- New accessor
  [`debiasedATT()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md)
  (with a
  [`debiasedATTWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATTWithSimulatedData.md)
  wrapper) returns a *debiased* overall-ATT point estimate and a
  uniformly-valid standard error from a fitted
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  object (`q < 1`). It is a complement to the fused plug-in interval
  (`fit$att_hat` / `fit$att_se`), which under-covers the aggregated
  overall ATT; the debiased interval restores asymptotically nominal
  coverage at roughly the efficiency of unrestricted ETWFE. The debiased
  point estimate differs from the fused `att_hat` (by the OLS identity
  it equals the ETWFE/OLS estimate in the ATT direction), so it is
  exposed as its own accessor rather than a `se_type` option. The
  standard error has a per-unit-clustered regression channel plus a
  cohort-weight channel that add under marginal cohort assignment /
  (Psi-IF); the assumptions are documented on
  [`?debiasedATT`](https://gregfaletto.github.io/fetwfePackage/reference/debiasedATT.md).
  Errors cleanly for `q >= 1` (no selection). (At this version it also
  errored for the high-dimensional `p >= NT` regime; that regime is
  supported as of 1.29.0.)
  ([\#291](https://github.com/gregfaletto/fetwfePackage/issues/291)).

## Version 1.27.3

### Bug fixes

- [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md),
  and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  no longer error on a fit produced with `indep_counts` when the treated
  cohorts adopt *later* than the earliest panel periods (e.g. cohorts
  adopting in 2005–2009 within a 2000–2010 panel). The accessors
  previously failed with `first_inds[G] <= n_vars is not TRUE`
  ([`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  /
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md))
  or `subscript out of bounds`
  ([`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)).
  The cause: the `indep_counts` path stored `cohort_probs` unnamed, so
  the cohort adoption timing could not be recovered and the accessors
  fell back to the earliest-timing layout, inconsistent with the actual
  number of treatment effects. `att_hat` / `att_se` / `catt_df` are
  unchanged by this fix (it only attaches the previously-missing cohort
  labels)
  ([\#288](https://github.com/gregfaletto/fetwfePackage/issues/288)).
  Older saved `indep_counts` fits also now recover their cohort timing
  (from `catt_df`) without re-fitting. Note: with `indep_counts` the
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  event-time estimates and the overall `att_hat` are (as before)
  re-weighted by the independent-sample cohort probabilities; the
  per-cell
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  estimates are unchanged by `indep_counts`.

## Version 1.27.2

### Improvements

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  now accept `density = 1`, which yields a fully dense (non-sparse)
  coefficient vector — every entry of the initial `theta` is nonzero.
  Previously `density` had to be *strictly* in `(0, 1)`; the accepted
  range is now `(0, 1]`. This supports simulating data in which the
  FETWFE sparsity assumption is maximally violated. `density <= 0`
  (which would zero every coefficient) and `density > 1` still error
  ([\#286](https://github.com/gregfaletto/fetwfePackage/issues/286)).

## Version 1.27.1

### Documentation

- Surfaced the fusion-penalty structure options on high-traffic
  documentation surfaces
  ([\#282](https://github.com/gregfaletto/fetwfePackage/issues/282)).
  The choice of fusion geometry — `fusion_structure = "cohort"`
  (default) vs. `"event_study"`, and the custom `fusion_matrix` override
  — is a core differentiator of FETWFE but was previously reachable only
  through a buried `@param`. It is now named in a new “Penalty and
  fusion structures” section of the README, cross-linked from the
  introductory and simulation vignettes to the existing “Choosing a
  fusion structure” vignette, pulled into
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)’s
  `@description`, and given a `@seealso` on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  (the two functions that expose `fusion_structure`).

## Version 1.27.0

### New features

- New accessor
  [`cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortTimeATTs.md)
  returns the fully disaggregated treatment effects — one row per
  `(cohort, time)` cell, with no averaging over either axis —
  complementing
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
  (per-cohort, time-averaged) and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  (per-event-time, cohort-averaged). Standard errors are the per-cell
  regression standard errors, recomputed from the fit exactly as
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  does (matching `simultaneousCIs(family = "all_post_treatment")` to
  floating-point precision); confidence intervals and p-values are
  pointwise. A cell zeroed out by the fusion/bridge penalty reports
  `estimate = 0`, `se = 0`, and `selected = FALSE`. Supports
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (like
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md));
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html) is
  supported via
  [`tidy.cohortTimeATTs()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortTimeATTs.md)
  (`term = "cohort_<g>_time_<t>"`)
  ([\#280](https://github.com/gregfaletto/fetwfePackage/issues/280)).

## Version 1.26.5

### Bug fixes

- `print.twfeCovs()` now accepts a `max_event_times` argument, for
  parity with the other estimators’ print methods, instead of erroring
  with “argument matched by multiple actual arguments” when one was
  supplied. The argument is a no-op for `twfeCovs` (its output has no
  event-study section)
  ([\#267](https://github.com/gregfaletto/fetwfePackage/issues/267)).
- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  /
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  now validate the `out_names` argument (it must be a list containing
  the four keys `time`, `unit`, `treatment`, and `response`) and raise a
  clear error naming that contract, instead of failing later with a
  cryptic internal message — including the case of a named character
  vector, which carries the right names but is indexed with `$`
  downstream
  ([\#268](https://github.com/gregfaletto/fetwfePackage/issues/268)).

## Version 1.26.4

### Improvements

- The reported model-size diagnostics `lambda.max_model_size`,
  `lambda.min_model_size`, and `lambda_star_model_size` (from
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and their `*WithSimulatedData` wrappers) now count the number of
  selected *features* and exclude the always-present intercept, matching
  the documentation (“ideally close to 0 / `p`”) and `glmnet`’s `df`
  convention. Previously each also counted the intercept, so the
  smallest model reported 1 instead of 0. **This shifts each of the
  three reported sizes down by 1.** It does *not* change `lambda_star`,
  the coefficients, the treatment-effect estimates, or their standard
  errors: the intercept is a constant offset on the BIC, so model
  selection is identical. Resolves the doc/behavior inconsistency in
  [\#269](https://github.com/gregfaletto/fetwfePackage/issues/269).

## Version 1.26.3

### Bug fixes

- The estimators
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
  now emit a warning when exactly one of `sig_eps_sq` / `sig_eps_c_sq`
  is supplied and the other is left `NA`. The two noise variances are
  estimated jointly by REML, so supplying only one silently discarded it
  (re-estimating both); the warning names the ignored value and notes
  that they must be supplied together or both omitted
  ([\#266](https://github.com/gregfaletto/fetwfePackage/issues/266)).

## Version 1.26.2

### Bug fixes

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) for the
  `FETWFE_tes` object returned by
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  now label cohorts by calendar adoption time (cohort `g` adopts at time
  `g + 1`), matching
  [`tidy.FETWFE_tes()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.FETWFE_tes.md)
  and the fitted estimators’ `catt_df$cohort`. Previously they used the
  1-based loop index, so the same cohort showed as e.g. “Cohort 1” under
  [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) but “Cohort 2”
  under [`tidy()`](https://generics.r-lib.org/reference/tidy.html). The
  convention now lives in one shared helper
  ([\#261](https://github.com/gregfaletto/fetwfePackage/issues/261)).

## Version 1.26.1

### Documentation

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  runnable `@examples` now guard their
  [`library(bacondecomp)`](https://rdrr.io/r/base/library.html) /
  `data(castle)` usage behind
  `if (requireNamespace("bacondecomp", quietly = TRUE)) { ... }`.
  `bacondecomp` is a Suggests-only dependency, so previously
  `example(fetwfe)` / `example(betwfe)` errored for users without it
  installed
  ([\#260](https://github.com/gregfaletto/fetwfePackage/issues/260)).
- Clarified
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)’s
  title/description: it estimates a single pooled treatment effect per
  cohort (not per-(cohort, time)), matching the body text; added the
  “Optional” qualifier to
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)’s
  `@param G`
  ([\#257](https://github.com/gregfaletto/fetwfePackage/issues/257)).

## Version 1.26.0

### New features

- [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now returns a fully-featured S3 object: a styled
  [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) plus
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) /
  [`glance()`](https://generics.r-lib.org/reference/glance.html)
  (broom), matching the three sibling estimators
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)).
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) and
  [`augment()`](https://generics.r-lib.org/reference/augment.html) are
  intentionally not defined —
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  estimates one pooled effect per cohort (so there is no per-(cohort,
  time) / event-study structure to plot) and its coefficient vector
  lives in a reduced cohort-level basis (so
  [`augment()`](https://generics.r-lib.org/reference/augment.html)’s
  fitted-value path does not match); both raise an informative error
  ([\#58](https://github.com/gregfaletto/fetwfePackage/issues/58)).

## Version 1.25.0

### Bug fixes

- [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  no longer perturbs the caller’s random-number generator. Under a
  covariate-dependent (`"multinomial"` / `"ordered"`) assignment DGP it
  integrates the expected cohort propensities by Monte Carlo, and that
  draw previously advanced the caller’s `.Random.seed` as a side effect.
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  is an analysis/truth function, so the integration now runs under a
  restored RNG (the per-cohort truth is unchanged): the caller’s
  `.Random.seed` is saved and restored, leaving the user’s stream
  untouched
  ([\#254](https://github.com/gregfaletto/fetwfePackage/issues/254)).

### New features

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md),
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  now accept `seed = NA` to draw from the ambient random-number
  generator silently (no
  [`set.seed()`](https://rdrr.io/r/base/Random.html) call), matching the
  behavior already available on
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md).
  As before, an explicit numeric `seed` calls
  [`set.seed()`](https://rdrr.io/r/base/Random.html) (reproducible draw,
  global RNG left advanced) and `seed = NULL` draws from the ambient
  stream; an invalid `seed` now reports a single canonical message
  (`"seed must be NULL, NA, or a single numeric value"`)
  ([\#254](https://github.com/gregfaletto/fetwfePackage/issues/254)).

## Version 1.24.0

### Breaking changes

- [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  now draws from the ambient random-number generator by default and **no
  longer reuses `coefs_obj$seed`** (the seed
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  used to build the coefficients). Previously
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  silently called `set.seed(coefs_obj$seed)` internally, so repeated
  calls on one coefficients object returned byte-identical panels and a
  preceding [`set.seed()`](https://rdrr.io/r/base/Random.html) was
  ignored. The new `seed` argument controls the panel RNG: the default
  (`seed = NULL`) draws from the ambient generator (respecting any
  preceding [`set.seed()`](https://rdrr.io/r/base/Random.html)) and
  emits a warning that this default changed; pass `seed = <integer>` to
  restore reproducibility (the same integer always yields the same
  panel), or `seed = NA` to use the ambient generator silently. To vary
  the panel across Monte Carlo replications, pass a different `seed`
  each replication instead of mutating `coefs_obj$seed`
  ([\#250](https://github.com/gregfaletto/fetwfePackage/issues/250)).

## Version 1.23.0

### Features

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (and the `*WithSimulatedData()` wrappers), along with
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
  now support a single treatment effect (one post-treatment period for
  the treated cohort), down to the true 2x2 case (`T = 2`, `G = 1`) and
  a late-adopting single cohort (`G = 1`, `T >= 3`, adopting in the
  final period). This removes the `num_treats >= 2` requirement added in
  [\#112](https://github.com/gregfaletto/fetwfePackage/issues/112),
  giving continuity for simulation sweeps over `T`
  ([\#251](https://github.com/gregfaletto/fetwfePackage/issues/251)). At
  `T = 2` – the unique configuration with nothing to fuse –
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  now warns that no fusion penalty applies and the bridge penalty
  reduces to individual shrinkage; the other estimators and the
  late-adopting case (which still fuses the time fixed effects) do not
  warn.

## Version 1.22.0

### Features

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (and the `*WithSimulatedData()` wrappers), along with
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
  now support a single treated cohort (`G = 1`): one cohort of units
  that adopt treatment plus never-treated units, rather than requiring
  at least two treated cohorts
  ([\#112](https://github.com/gregfaletto/fetwfePackage/issues/112)). At
  least two treatment effects (two post-treatment periods for the
  treated cohort) are still required so the dynamic-effect fusion has
  something to fuse; a panel with a single post-treatment period
  (e.g. `T = 2`, or a cohort adopting in the final period) is rejected
  with a clear message.

## Version 1.21.1

### Minor improvements

- The estimator input validation now rejects `sig_eps_sq = 0` with a
  clear “must be positive” error. Previously only negative values were
  rejected, and a zero noise variance produced an opaque downstream
  failure (the GLS transform `1 / sqrt(sig_eps_sq)` is non-finite). Part
  of a small internal cleanup batch
  ([\#185](https://github.com/gregfaletto/fetwfePackage/issues/185))
  that also hardens several internal invariants and the integer return
  types of internal index helpers.

## Version 1.21.0

### Features

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  (and
  [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md))
  gain a `fusion_matrix` argument: an optional user-supplied
  `num_treats x num_treats` forward-differences matrix `D_N` for the
  treatment-effect block. When supplied it overrides `fusion_structure`
  for that block (the estimator uses `solve(fusion_matrix)` internally),
  letting advanced users encode arbitrary identifying-restriction
  structures beyond the two built-ins. The rows/columns follow the
  cohort-major `(g, t)` order of `getFirstInds()` / `getTreatInds()`.
  Under the paper’s fixed-dimension scoping any finite, invertible `D_N`
  inherits the inferential guarantees (Assumption (D) of Faletto 2025),
  so
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  validates only that `fusion_matrix` is finite and invertible (else it
  stops); a numerically near-singular `D_N` still fits but triggers a
  [`warning()`](https://rdrr.io/r/base/warning.html).
  `fusion_matrix = NULL` (the default) is byte-identical to prior
  behavior
  ([\#236](https://github.com/gregfaletto/fetwfePackage/issues/236)).

## Version 1.20.0

### Features

- [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  gain a `fusion_structure` argument (`"cohort"` or `"event_study"`),
  the simulation-side companion to the
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  argument added in 1.19.0. Under `"event_study"` the generated true
  coefficients are sparse in the event-study basis (treatment effects
  that share the same time since treatment are fused across cohorts),
  letting simulation studies generate truth matched to the event-study
  penalty. `"cohort"` (the default) is byte-identical to prior behavior.
  The returned `FETWFE_coefs` object carries (and prints) a
  `fusion_structure` slot, and the “Choosing a fusion structure”
  vignette now generates its event-study example natively via this
  argument
  ([\#237](https://github.com/gregfaletto/fetwfePackage/issues/237)).

## Version 1.19.1

### Documentation

- Added a vignette (“Choosing a fusion structure: cohort vs. event-study
  penalties”) demonstrating the two
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  `fusion_structure` options side-by-side on a simulated panel, with
  guidance on when to prefer each and a note distinguishing the
  estimation-time `fusion_structure = "event_study"` penalty from the
  reporting-time `family = "event_study"` aggregation
  ([\#40](https://github.com/gregfaletto/fetwfePackage/issues/40)).

## Version 1.19.0

### Features

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  gains a `fusion_structure` argument (`"cohort"` or `"event_study"`).
  Under `"event_study"` the treatment-effect fusion penalty fuses
  effects at the same time since treatment (event time `e = t - g`)
  across cohorts, instead of the default within-cohort / between-cohort
  two-way fusion — the event-study identifying restriction common in
  applied DiD. This shrinks toward an event-study structure when the
  data support it, recovering event-time-structured effects with smaller
  error than the default. The event-study penalty satisfies the same
  theoretical guarantees as the default (Faletto 2025, event-study
  singular-value lemma): same singular-value constants, so every
  consistency / selection / asymptotic-normality result transfers
  verbatim. `"cohort"` (the default) is byte-identical to prior behavior
  ([\#40](https://github.com/gregfaletto/fetwfePackage/issues/40)).
- Note:
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  objects now carry a `fusion_structure` slot. Saved fits from prior
  versions lack it and will fail validation when passed to
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md),
  or
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md);
  re-fit under 1.19.0 to restore compatibility.

## Version 1.18.1

### User-facing

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) on a
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  (`FETWFE_tes`) object now display a “Cohort assignment DGP” section –
  the assignment type, strength, and propensity-derived cohort weights –
  for objects generated under a covariate-dependent DGP
  (`assignment_type = "multinomial"` or `"ordered"`). Marginal-DGP
  objects print exactly as before. To support this,
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  output additionally carries the `assignment_type` and
  `assignment_strength` slots, copied from the source `FETWFE_coefs`
  ([\#189](https://github.com/gregfaletto/fetwfePackage/issues/189)).
- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  now warn when `lambda.max`, `lambda.min`, or `nlambda` are supplied
  under the default `lambda_selection = "cv"`, which builds its own
  cross-validation grid and ignores them. Set `lambda_selection = "bic"`
  to use a custom lambda grid
  ([\#185](https://github.com/gregfaletto/fetwfePackage/issues/185)).

## Version 1.18.0

### Inference

- `catt_df` (cohort ATTs) and
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  now report a multiplicity-adjusted `p_value` that follows the fit’s
  `ci_type`, completing the simultaneous- inference default introduced
  in [\#197](https://github.com/gregfaletto/fetwfePackage/issues/197)
  ([\#200](https://github.com/gregfaletto/fetwfePackage/issues/200)).
  Under `ci_type = "simultaneous"` (the default) the `p_value` is the
  single-step max-T (family-wise) adjusted p-value – the exact dual of
  the simultaneous band, so a coefficient lies outside its `1 - alpha`
  band iff its adjusted `p_value < alpha`. Under `ci_type = "pointwise"`
  the `p_value` stays the per-effect Wald p-value (unchanged). The
  adjustment reuses the joint covariance assembled for the band
  ([`mvtnorm::pmvnorm()`](https://rdrr.io/pkg/mvtnorm/man/pmvnorm.html);
  Bonferroni under `se_type = "conservative"`), and
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  now returns the per-effect `adjusted_p_values`. The overall-ATT
  `att_p_value` is a single scalar (`K = 1`) and is unchanged.

## Version 1.17.5

### Performance

- Vectorized `getBetaBIC()`’s BIC-path coefficient selection
  ([\#168](https://github.com/gregfaletto/fetwfePackage/issues/168),
  [\#169](https://github.com/gregfaletto/fetwfePackage/issues/169)): the
  per-`lambda` loop’s separate matrix-vector products are now a single
  BLAS-3 matrix multiply, and the redundant per-`lambda` `O(N*T)` scan
  for non-finite fitted values in `sse_bridge()` was dropped, giving
  roughly a 1.4x speedup of the selection step when
  `lambda_selection = "bic"`. The selected coefficients and all
  downstream estimates are byte-identical to the previous
  implementation.

## Version 1.17.4

### Documentation and messages

- Doc/message sweep
  ([\#208](https://github.com/gregfaletto/fetwfePackage/issues/208)):
  corrected stale documentation introduced by the
  [\#192](https://github.com/gregfaletto/fetwfePackage/issues/192)/#197
  simultaneous-CI changes –
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)’s
  `ci_low`/`ci_high` are now described by the fit’s `ci_type`
  (simultaneous by default) rather than as a “Wald CI”;
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)’s
  `se_type` references and the `custom`-family variance caveat were
  clarified (the `Sigma_2 = 0` simplification is anti-conservative for a
  contrast that pools across cohorts in a probability-weighted way); and
  notes were added on
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)’s
  `G = NULL` default and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)’s
  deterministic re-seeding. In addition, `check_etwfe_core_inputs()` now
  emits the same friendly single-cohort error message as
  `prep_for_etwfe_core()` instead of a bare `stopifnot` failure.

## Version 1.17.3

### Bug fixes

- Fixed: removed a duplicated `ci_type` entry from the
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md)
  `@return` documentation, so the slot is listed once (not twice) in
  [`?fetwfe`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`?fetwfeWithSimulatedData`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md).
  The `doc-slot-parity` test now also guards against duplicate top-level
  `@return` items.
  ([\#206](https://github.com/gregfaletto/fetwfePackage/issues/206))

## Version 1.17.2

### Bug fixes

- Fixed: `getGramInv()` now degrades gracefully (a warning plus
  `calc_ses = FALSE`) instead of aborting with an uncaught LAPACK
  “system is computationally singular” error when the selected-feature
  Gram is near-singular (reciprocal condition number below
  [`solve()`](https://rdrr.io/r/base/solve.html)’s tolerance). The
  singularity guard is now condition-number-aware and
  [`solve()`](https://rdrr.io/r/base/solve.html) is wrapped in a
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) routing to the
  same fallback.
  ([\#205](https://github.com/gregfaletto/fetwfePackage/issues/205))

## Version 1.17.1

### Bug fixes

- Fixed:
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now honors its `alpha` argument when building the default simultaneous
  confidence band (previously the band was always computed at
  `alpha = 0.05` regardless of the requested level). The class gains an
  `alpha` slot.
  ([\#204](https://github.com/gregfaletto/fetwfePackage/issues/204))

## Version 1.17.0 (2026-06-01)

### Deprecations

- The user-facing cohort-count is now named **`G`** (the canonical
  name), matching the `did` / Callaway-Sant’Anna staggered-adoption
  convention. This applies to the
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  /
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  /
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  cohort-count argument, the returned-list field on every estimator
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
  and on the simulation objects (`FETWFE_coefs`, `FETWFE_simulated`,
  `FETWFE_tes`), and the [`print()`](https://rdrr.io/r/base/print.html)
  / [`summary()`](https://rdrr.io/r/base/summary.html) display
  (`Treated cohorts (G)`). The old name `R` is **deprecated**: passing
  `R =` to those functions still works but emits a one-time warning and
  is mapped to `G`, and the `$R` field is still populated (with the same
  value as `$G`). The deprecated `R` argument and `$R` field will be
  removed in a future release; pass `G` (and read `$G`) to silence the
  warning and adopt the new name
  ([\#41](https://github.com/gregfaletto/fetwfePackage/issues/41)).

### Bug fixes

- Replaced three non-ASCII characters (`Ψ`, `′`, `→`) in the roxygen
  documentation of
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and
  [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md)
  with LaTeX-safe `\eqn{}` equivalents, so the PDF reference manual
  builds. These characters were introduced with the simultaneous-CI /
  tight-Gaussianity documentation in 1.15.0–1.16.0 and would have failed
  `R CMD check`’s PDF-manual build at the next CRAN submission
  (`devtools::check()` runs with `--no-manual`, so the per-PR checks did
  not surface them).

## Version 1.16.0 (2026-06-01)

### Changed defaults

- Behavior change: the default confidence-interval bounds reported for
  cohort-specific ATTs (`catt_df$ci_low` / `catt_df$ci_high`, also
  surfaced by
  [`cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)
  and [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html))
  and for event-study effects
  ([`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md),
  shown in `print` / `summary` / `plot` and surfaced by
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)) are
  now **simultaneous (family-wise, uniform) bands** rather than
  per-effect pointwise Wald intervals
  ([\#197](https://github.com/gregfaletto/fetwfePackage/issues/197)).
  Each family’s band now covers all of its effects jointly with
  probability `1 - alpha`, matching the default presentation of
  `did::aggte(cband = TRUE)` (which uses a multiplier bootstrap;
  `fetwfe` uses the parametric
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  machinery added in 1.15.0). A new fit-time argument
  `ci_type = c("simultaneous", "pointwise")` (default `"simultaneous"`)
  controls this; pass `ci_type = "pointwise"` to
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  to restore the exact pre-1.16.0 bounds everywhere (the
  [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
  outputs included). Only the interval bounds change: standard errors,
  per-cohort p-values, selection flags, and the overall-ATT confidence
  interval are identical under both settings.

### Dependencies

- `mvtnorm` moved from `Suggests` to `Imports`. Because simultaneous
  confidence bands are now computed by default at fit time, `mvtnorm` is
  no longer optional (a default whose output depended on whether a
  suggested package were installed would not be reproducible).

## Version 1.15.1 (2026-06-01)

### Documentation

- Expanded the inference vignette
  ([`vignette("inference_vignette")`](https://gregfaletto.github.io/fetwfePackage/articles/inference_vignette.md))
  with a new section explaining FETWFE’s restriction selection
  consistency (Faletto 2025, Theorem 6.2) as an implicit test of the
  zero-effect null: a cohort the bridge penalty selects out
  (`catt_df$selected == FALSE`, `p_value == NA`) is the asymptotic
  conclusion that the cohort’s true effect is zero — a stronger
  statement than a confidence interval on an unregularized estimator can
  provide, where an exactly-zero estimate is a measure-zero event. The
  section attributes the conclusion to the `selected` flag (not a Wald
  statistic, which the paper notes cannot test the zero null), states
  the `q < 1` caveat, and includes a controlled-truth simulated worked
  example in which FETWFE selects out exactly the truly-zero cohort.
  Also corrected a stale theorem cross-reference in the cluster-robust
  section (the bridge oracle property is Theorem 6.3, not 6.2)
  ([\#30](https://github.com/gregfaletto/fetwfePackage/issues/30)).

## Version 1.15.0 (2026-05-31)

### New features

- Added
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  ([\#192](https://github.com/gregfaletto/fetwfePackage/issues/192)): a
  new exported S3 generic that returns parametric simultaneous
  `(1 - alpha)` confidence intervals over user- specified families of
  treatment effects from a fitted
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  object. The simultaneous critical value is the `(1 - alpha)` quantile
  of `max_k |Z_k|` under the joint multivariate-normal distribution of
  the effect family, computed via
  `mvtnorm::qmvnorm(..., algorithm = mvtnorm::GenzBretz())` (mvtnorm’s
  default quasi-Monte Carlo integration; deterministic in its inputs via
  an internal fixed seed that does not perturb the caller’s random
  stream), under Faletto (2025) Theorem (c’) tight Gaussianity and
  Assumption (Psi-IF). Supports four families: `"event_study"` (one
  effect per post- treatment event time), `"cohort"` (one effect per
  treated cohort), `"all_post_treatment"` (one effect per `(r, t)`
  cell), and `"custom"` (a user-supplied `K x num_treats` contrast
  matrix matching the `multcomp::glht()` convention). Returns a
  `simultaneous_cis` S3 object with a `$ci` data frame (estimate /
  simultaneous / pointwise CIs side by side), `$critical_value`,
  `$pointwise_critical_value` (`qnorm(1 - alpha/2)`, for reference), and
  `$bonferroni_critical_value` (`qnorm(1 - alpha/(2K))`, for reference;
  strictly larger than the simultaneous critical value when effects are
  positively correlated, as is typical in DiD). Includes `print` /
  `tidy` / `plot` methods following the existing S3 patterns;
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) requires
  `ggplot2` (already in Suggests). `mvtnorm` is added to `Suggests`
  (used only when this function is called; the defensive
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) guard
  fires with an actionable [`stop()`](https://rdrr.io/r/base/stop.html)
  if missing, and only when `K > 1` and `se_type != "conservative"`). A
  new vignette section in `inference_vignette.Rmd` shows a worked
  event-study example contrasting simultaneous vs per-point CIs.

### Refactor

- Consolidated three existing inline Jacobian-build sites
  (`getSecondVarTermOLS`, `getSecondVarTermDataApp`,
  `.event_study_var2_fetwfe`) into a single `.build_jacobian()` helper
  in `R/variance_machinery.R`
  ([\#192](https://github.com/gregfaletto/fetwfePackage/issues/192);
  WORKFLOW_LESSONS §14 Class A: the third copy triggers a refactor,
  ahead of
  [`simultaneousCIs()`](https://gregfaletto.github.io/fetwfePackage/reference/simultaneousCIs.md)
  becoming a fourth call site). Byte-identity of the overall-ATT,
  per-cohort CATT, and per- event-time event-study standard errors was
  verified pre- and post- refactor.

## Version 1.14.1 (2026-05-31)

### New features

- Added optional `assignment_interactions` and
  `assignment_interaction_strength` arguments to
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  ([\#191](https://github.com/gregfaletto/fetwfePackage/issues/191)).
  When non-`NULL`, the covariate-dependent propensity DGPs introduced in
  1.14.0 gain pairwise multiplicative interaction terms (including
  self-interactions / quadratic terms via `c(j, j)`) in the linear
  predictor — only inside the propensity model; the outcome model
  continues to use the original `X`. Pairs are canonicalized to
  `c(min, max)` and silently deduplicated. The `assignment_coefs` slot
  on `FETWFE_coefs` gains `$interactions` and `$delta` sub-slots; a new
  top-level `$assignment_interaction_strength` slot mirrors
  `$assignment_strength`.
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  also gains a `verbose = FALSE` argument; setting `verbose = TRUE`
  emits a [`message()`](https://rdrr.io/r/base/message.html) when
  canonicalization removes duplicate or unordered pairs (default is
  silent — users can verify the final canonical list via
  `coefs$assignment_coefs$interactions`). Unlocks adversarial-
  propensity Monte Carlo DGPs for the FETWFE vs Callaway-Sant’Anna
  comparison work tracked at
  [\#140](https://github.com/gregfaletto/fetwfePackage/issues/140).
  Default `assignment_interactions = NULL` preserves v1.14.0 behavior
  byte-identically on every existing test.

## Version 1.14.0 (2026-05-30)

### New features

- Added covariate-dependent cohort-assignment DGPs to
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  ([\#162](https://github.com/gregfaletto/fetwfePackage/issues/162)).
  New arguments `assignment_type` (`"marginal"` / `"multinomial"` /
  `"ordered"`) and `assignment_strength` control whether cohort
  membership in the simulated panel is drawn marginally (the current
  default behavior, preserved byte-identically) or from a
  multinomial-logit or ordered-logit (proportional-odds)
  propensity-score model over the covariates. The `FETWFE_coefs` object
  gains `$assignment_type`, `$assignment_strength`, and
  `$assignment_coefs` slots; the `FETWFE_tes` object gains a
  `$cohort_weights` slot.
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  updated to compute the propensity-weighted population ATT truth under
  the new DGPs via Monte Carlo integration over the covariate
  distribution, matching Eq. `att.estimator.weighted` (Faletto 2025,
  line 837). New `simulation_vignette.Rmd` section demonstrates the
  three DGP modes side-by-side with worked examples. Unlocks realistic
  Monte Carlo studies where FETWFE has to handle
  conditional-on-covariate cohort selection (relevant to the FETWFE vs
  Callaway-Sant’Anna comparison work tracked at
  [\#140](https://github.com/gregfaletto/fetwfePackage/issues/140)).

## Version 1.13.8 (2026-05-30)

### Internal

- Deleted an unreachable `if (length(cohorts) == 0) stop(...)` block in
  `idCohorts()`
  ([\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)
  DC1). The block sits AFTER an unconditional
  `cohorts[[as.character(times[1])]] <- character()` insertion, so
  `length(cohorts) >= 1` always by the time it runs. The actual “all
  units treated in first period” catch lives earlier in the function at
  `if (length(units) == 0) stop(...)`. Zero behavior change; 5 lines
  deleted.

- Dropped a vestigial `sel_inds` list and the now-unused `first_inds`
  parameter from `getSecondVarTermOLS()` in `R/variance_machinery.R`
  ([\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)
  DC2). The list was built solely to feed a tautological
  `stopifnot(all.equal(...))` assertion; the Jacobian construction below
  it never read the list. Both call sites (`getTeResultsOLS()` and the
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  dispatcher) updated to stop passing `first_inds`. The sibling function
  `getSecondVarTermDataApp()` keeps its own `sel_inds` — there it is
  genuinely used to slice `d_inv_treat_sel`. Zero behavior change.

- Closed the cross-estimator parity gap from PR
  [\#144](https://github.com/gregfaletto/fetwfePackage/issues/144)
  ([\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)).
  FETWFE fits now expose `fit$calc_ses` at top level, matching
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).
  Value is identical to `fit$internal$calc_ses` (already present).
  `.EXPECTED_SLOTS_FETWFE` and the `@return` doc updated. Pure addition;
  no existing slot removed.

### Documentation

- Reworded the misleading “canonical path is `$internal` going forward”
  comment in `R/etwfe_class.R`, `R/betwfe_class.R`, `R/twfeCovs_class.R`
  to match what the code actually does
  ([\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)). PR
  [\#154](https://github.com/gregfaletto/fetwfePackage/issues/154)’s
  `$internal` migration was paused without ever being completed — the
  print extractors in each class file still read top-level — so “going
  forward” was forward-looking but inaccurate. The new comment correctly
  identifies which sub-slots are duplicated at top level (the first
  five: `X_ints`, `y`, `X_final`, `y_final`, `calc_ses`) and which live
  only under `$internal` (`variance_components`, `first_year`).

- Reworded 3 inline-source “The five slots” comments at `R/fetwfe.R`,
  `R/betwfe_core.R`, `R/twfeCovs.R` to match the post-#179 roxygen
  wording
  ([\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)
  carry-over from
  [\#179](https://github.com/gregfaletto/fetwfePackage/issues/179)).
  Both reviewers of
  [\#179](https://github.com/gregfaletto/fetwfePackage/issues/179)
  flagged these as scope-appropriate for
  [\#180](https://github.com/gregfaletto/fetwfePackage/issues/180)
  because they contained both the now-stale “five slots” wording and the
  now-retired “canonical going forward” claim.

## Version 1.13.7 (2026-05-30)

### Documentation

- Fixed three roxygen documentation issues in the four estimator entry
  points and their `*WithSimulatedData()` wrappers
  ([\#179](https://github.com/gregfaletto/fetwfePackage/issues/179)):
  1.  eight `@return \item{se_type}{}` parenthetical notes across
      `R/fetwfe.R` / `R/betwfe_core.R` / `R/twfeCovs.R` listed only
      `"default"` and `"cluster"`, dropping `"conservative"` (added in
      v1.12.0 / PR
      [\#163](https://github.com/gregfaletto/fetwfePackage/issues/163));
      they now correctly list all three values;
  2.  six `@return $internal` describe-blocks said “The five sub-slots
      are also duplicated at top level” but the describe-list contained
      seven sub-slots; the framing now correctly notes that
      `variance_components` and `first_year` live only under
      `$internal`; (c) the internal helper `checkFetwfeInputs()` was
      missing `@param` lines for `lambda_selection`, `cv_folds`, and
      `cv_seed`. Zero behavior change; affects rendered help pages only.

## Version 1.13.6 (2026-05-29)

### Bug fixes

- Guarded against integer overflow in `getBetaBIC()`’s BIC formula
  (`R/fetwfe_core.R`) at panels with
  `N * T > .Machine$integer.max ≈ 2.15e9`
  ([\#178](https://github.com/gregfaletto/fetwfePackage/issues/178)).
  Coerces `N * T` to numeric before multiplying, mirroring the existing
  `getBetaCV()` safeguard. No user-visible change at realistic panel
  sizes; the BIC opt-in path on \>2.15e9-cell panels now computes
  correctly instead of failing with an unhelpful `stopifnot` trace.

### Internal

- Rewrote `test-gls-kronecker-block-apply-165.R`
  ([\#178](https://github.com/gregfaletto/fetwfePackage/issues/178)) to
  call `.estimate_variance_and_gls()` directly rather than re-deriving
  both sides of the block-apply identity inline. The previous test
  asserted an algebraic identity that holds by construction; the new
  test pins the production function’s `y_gls` / `X_gls` against an
  explicit-Kronecker reference, so a future refactor that silently
  breaks the GLS reshape step is caught here rather than via downstream
  end-to-end tests.

- Sharpened the `tidy.eventStudy(es, conf.level = ...)` regression test
  in `test-broom-methods.R`
  ([\#178](https://github.com/gregfaletto/fetwfePackage/issues/178)).
  The previous parametric assertion `(td_99 width) >= (td_95 width)`
  held even if `conf.level` were completely ignored; the new sharp
  `expect_equal((qnorm(0.995) - qnorm(0.975)) * std.error)` form pins
  the exact CI half-width formula.

## Version 1.13.5 (2026-05-29)

### Bug fixes

- Fixed a silent RNG-state regression introduced in v1.13.0
  ([\#177](https://github.com/gregfaletto/fetwfePackage/issues/177)):
  every default-path
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  call was overwriting the caller’s `.GlobalEnv$.Random.seed` because
  `getBetaCV()` in `R/fetwfe_core.R` called `set.seed(cv_seed)` without
  saving and restoring the previous state. Wrapped the `set.seed` call
  in an `on.exit({ assign(".Random.seed", old, envir = .GlobalEnv) })`
  guard so the caller’s RNG state is preserved across the fit. The
  v1.12.x default BIC path was unaffected (it never set a seed); this
  fix restores RNG semantics to that prior behavior on the CV-default
  path. Estimator output is unchanged.

## Version 1.13.4 (2026-05-29)

### Bug fixes

- Fixed
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  on panels with non-consecutive cohort years. PR
  [\#156](https://github.com/gregfaletto/fetwfePackage/issues/156)
  (closing
  [\#138](https://github.com/gregfaletto/fetwfePackage/issues/138))
  wrapped the `eventStudy(x)` call inside `print.<class>()` and
  `summary.<class>()` in `tryCatch(..., error = function(e) NULL)`; on
  panels where treated cohorts adopt at scattered time indices (the
  canonical
  [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  panel: states adopt no-fault divorce in 1969-1985 with gaps at 1978,
  1979, 1981, 1982, 1983) the underlying
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  raised `first_inds[R] <= n_vars is not TRUE` inside
  `genInvTwoWayFusionTransformMat()` because `getFirstInds(R, T)` and
  `getNumTreats(R, T)` both assumed cohorts adopt at consecutive offsets
  `2, 3, ..., R + 1`. The tryCatch then silently omitted the section, so
  users on real-world panels saw nothing where the Event Study block
  should have rendered. Two layers of fix:
  - **Layer A (no silent swallow).** The `tryCatch` swallow in
    `R/class_helpers.R::.print_estimator_output()` and
    `.summary_estimator_output()` is removed.
    [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)’s
    contract is “succeeds on any fit produced by
    [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
    /
    [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
    /
    [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
    /
    [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)”;
    if it fails on a valid fit, that is always a bug and the error
    propagates.
  - **Layer B (offset-aware D-inverse).** A new internal helper
    `getFirstIndsFromOffsets(cohort_offsets_int, T)` (in `R/utility.R`)
    parallels `getFirstInds(R, T)` but accepts an arbitrary
    strictly-increasing vector of cohort offsets. The helper formula
    `first_inds[r] = 1 + sum_{k < r} (T - offsets[k] + 1)` reduces to
    the existing `1 + (r - 1) * (2 * T - r) / 2` when
    `offsets = c(2, 3, ..., R + 1)`.
    [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
    derives the actual offsets from `names(x$cohort_probs)`
    (treatment-start years) and `x$internal$first_year` (a new internal
    slot exposed by `prepXints()`); if the cohort labels are not
    integer- coercible (synthetic `genCoefs`-based fixtures) the path
    falls back to `getFirstInds(R, T)`, preserving byte-identical
    results on the synthetic test suite. The validity set `V_e` at each
    event time is reworked from `seq_len(R) <= T - 1 - e` to the
    offset-aware `cohort_offsets_int <= T - e` for the same reason.
    Issue
    [\#174](https://github.com/gregfaletto/fetwfePackage/issues/174).

### Internal

- New `$internal$first_year` slot on `fetwfe`, `etwfe`, `betwfe`,
  `twfeCovs` results (integer or numeric scalar; the first (earliest)
  `time_var` value in the panel after `idCohorts()` processing).
  Surfaced from `prepXints()`. Used by
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  to map cohort labels to panel-time-index offsets. Added to all four
  `.EXPECTED_INTERNAL_SLOTS_*` vectors and documented in the estimators’
  `@return` blocks. Pure-additive change.

### Breaking change for v1.13.3-or-earlier serialized fits

- The new `$internal$first_year` slot is added to
  `.EXPECTED_INTERNAL_SLOTS_<CLASS>` on all four estimator classes, so
  `.validate_<class>()` stops with `"Missing slot(s): first_year"` when
  [`print()`](https://rdrr.io/r/base/print.html) or
  [`summary()`](https://rdrr.io/r/base/summary.html) is called on a fit
  serialized under v1.13.3 or earlier. This matches the established
  convention from
  [\#85](https://github.com/gregfaletto/fetwfePackage/issues/85) (the
  validator framework) and recurs with every prior
  `.EXPECTED_INTERNAL_SLOTS_*` addition (most recently
  `variance_components` in
  [\#141](https://github.com/gregfaletto/fetwfePackage/issues/141) /
  [\#146](https://github.com/gregfaletto/fetwfePackage/issues/146) / PR
  [\#163](https://github.com/gregfaletto/fetwfePackage/issues/163),
  v1.12.0). Users with saved v1.13.3 fits need to re-fit under v1.13.4.

## Version 1.13.3 (2026-05-28)

### Performance

- Vectorized `my_scale()` in `R/utility.R` (called once per
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  /
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  call from `prep_for_etwfe_regression()`). Replaced the per-column
  `apply(x, 2, sd)` R-level loop with a single-pass `colSums(x_c^2)`-
  based variance, and the two `sweep(..., FUN = "-" | "/")` calls with
  broadcasted `rep(..., each = nrow(x))` subtract / divide. ~2.4x
  speedup on the function itself (10000 x 50 fixture). Output is
  numerically identical to the prior implementation up to floating-point
  reorder noise (~1e-15) on realistic full-rank inputs. The
  byte-identical-BIC regression test pinned in v1.13.0
  ([\#164](https://github.com/gregfaletto/fetwfePackage/issues/164))
  passes byte-identically post-this-change, confirming the production
  code paths are unaffected. Issue
  [\#167](https://github.com/gregfaletto/fetwfePackage/issues/167).

## Version 1.13.2 (2026-05-28)

### Performance

- Vectorized `idCohorts()`’s per-unit row-filter loop in `R/utility.R`
  (previously `O(N^2 * T)` due to a `df[df[, unit_var] == s, ]` filter
  inside a `for (s in units)` loop). The post-fix path sorts the data
  frame once by `(unit_var, time_var)`, tabulates per-unit row counts,
  and runs the balance check, absorbing-state check, and cohort
  assignment via column-wise operations on a reshaped `T x N` treatment
  matrix. Same observable behavior: identical balance and
  absorbing-state violation messages (single grouped
  [`stop()`](https://rdrr.io/r/base/stop.html), same
  lexicographically-sorted truncated listing), identical
  first-period-treated
  [`warning()`](https://rdrr.io/r/base/warning.html), identical return
  shape. `idCohorts()` itself is ~15x faster at N = 2000, T = 5;
  end-to-end
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  at the Phase B fixture speeds up an additional 1.3x on top of
  [\#165](https://github.com/gregfaletto/fetwfePackage/issues/165), for
  a combined **7.6x vs. pre-#165**. Issue
  [\#166](https://github.com/gregfaletto/fetwfePackage/issues/166).

## Version 1.13.1 (2026-05-28)

### Performance

- Replaced an explicit
  `kronecker(diag(N), Omega_sqrt_inv) %*% (y | X_mod)` GLS whitening
  step in `.estimate_variance_and_gls()` with the block-apply identity
  `(I_N kron A) %*% vec(M) = vec(A %*% M)`. The pre-fix code allocated
  an `(N*T) x (N*T)` Kronecker matrix on every call (50 MB at N = 500,
  800 MB at N = 2000) before multiplying it by `y` and `X_mod`; the
  post-fix code allocates nothing larger than the inputs and outputs.
  End-to-end measured speedups on the Phase B fixture: **3.6× at N = 500
  / 5.7× at N = 2000**. The identity is algebraically exact and verified
  bit-identical (16-digit parity) on randomized fixtures; new direct
  test in `tests/testthat/test-gls-kronecker-block-apply-165.R`. The
  speedup carries verbatim to
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (all four estimators share the GLS step). Issue
  [\#165](https://github.com/gregfaletto/fetwfePackage/issues/165).

## Version 1.13.0 (2026-05-28)

### Breaking change

The default `lambda_selection` for
[`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
and
[`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
is now `"cv"` (10-fold cross-validation on `cv.grpreg`), replacing the
previous BIC-based selection. Empirical validation across multiple
simulation regimes
([\#164](https://github.com/gregfaletto/fetwfePackage/issues/164))
showed that the prior BIC selection produced biased overall-ATT
estimates at moderate sample sizes — 95% Wald CI coverage was as low as
0.00 at N = 2000 with the paper’s second-simulation parameters, and
collapsed from 0.83 to 0.33 between N = 120 and N = 500 in the paper’s
first-simulation high-dim regime. The new CV default restores
near-nominal coverage in every tested regime and additionally has the
lowest MSE in the high-dim regime that FETWFE was originally designed
for.

To recover the prior behavior:

``` r

fetwfe(..., lambda_selection = "bic")
betwfe(..., lambda_selection = "bic")
```

This is a numerical-results-change-for-default-callers release.
Confidence intervals and point estimates from the new default may differ
substantially from prior versions on the same data; see the inference
vignette section “Choosing the bridge penalty parameter” for guidance.

### New features

- `lambda_selection` parameter on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (and the `WithSimulatedData` wrappers).
- `cv_folds` and `cv_seed` parameters control the CV fitting (defaults
  `10L` and `NULL`; the latter defaults internally to
  `as.integer(N * T)` for per-dataset reproducibility without requiring
  the user to specify a seed).
- Result objects include new top-level slots `lambda_selection`,
  `cv_folds`, `cv_seed`.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) exposes
  all three.
- `inference_vignette.Rmd` updated with a new “Choosing the bridge
  penalty parameter” subsection documenting the default change and the
  BIC opt-out.

Issue [\#164](https://github.com/gregfaletto/fetwfePackage/issues/164).

## Version 1.12.0 (2026-05-27)

### Breaking changes

- The default `att_se` value now uses the tight Gaussian variance
  `sqrt(att_var_1 + att_var_2)` from paper Theorem
  `te.asym.norm.thm`(c$`'`$) under Assumption (Psi-IF). (Psi-IF) is
  satisfied by the package’s default cohort sample-proportions estimator
  `hat_pi_r = N_r / N`, by multinomial-logit MLE, by any GLM on `W | X`,
  and by kernel/series regression of `1{W = r}` on `X`, so the new
  default SE is asymptotically exact for the package’s default estimator
  out of the box. Previous versions returned the conservative
  Cauchy-Schwarz upper bound
  `sqrt(att_var_1 + att_var_2 + 2 * sqrt(att_var_1 * att_var_2))` as the
  same-data default. The new default SE is strictly narrower; the
  corresponding CIs are strictly tighter. To recover the prior
  conservative behavior, pass `se_type = "conservative"` (intended for
  non-(Psi-IF) propensity-score estimators like
  Robins-Rotnitzky-augmented doubly-robust, which the package does not
  currently implement).

- `se_type = "cluster"` users will also see a numerical shift in
  `att_se` between 1.11.7 and 1.12.0. The cluster path’s `V_1` (the
  Liang-Zeger cluster-sandwich quadratic form) and `V_2` (the
  propensity-score contribution) are now combined via the same tight
  formula `sqrt(V_1 + V_2)` by default. To recover the prior
  conservative cluster behavior, pass `se_type = "conservative"` (the
  cluster sandwich is then no longer applied — the conservative path
  uses the model-based V_1 and the Cauchy-Schwarz combination).

### New features

- New named slots on the fitted-object’s `internal$variance_components`
  block expose the paper’s variance decomposition by name. `V_1` is the
  Kock-2013 regression-coefficient variance contribution
  (`sigma^2 alpha' Sigma^{-1} alpha`); `V_2` is the propensity-score
  variance contribution (`v_psi(beta_0, S)`); both correspond to the
  per-unit paper-notation rescaling `V_1 = N * att_var_1`,
  `V_2 = N * att_var_2`.

- Unit-scaled variance estimators `tilde_v_N := hat_v_N / T` from paper
  line 2006 exposed alongside `V_1` / `V_2` on the variance-components
  block. `tilde_v_N` is the headline value backing `att_se`; the four
  cataloged unit-scaled variance estimators (`tilde_v_N_C`,
  `tilde_v_N_C_pi_hat`, `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`)
  correspond to the paper’s equations `v.n.r.t.att.const`,
  `v.n.r.t.att.rand`, `v.n.r.t.att.rand.cons`, and
  `var.est.kock.wooldridge.subgauss.cons` respectively. The Wald CI is
  `[hat_T_N +- qnorm(1 - alpha/2) * sqrt(tilde_v_N / N)]` (paper Eq.
  `conf.int.form`). Issue
  [\#146](https://github.com/gregfaletto/fetwfePackage/issues/146).

- `inference_vignette.Rmd` reframed: same-data inference is now Gaussian
  under (Psi-IF) by default; the conservative subgaussian path is
  documented as the fallback for non-(Psi-IF) propensity-score
  estimators. The vignette also walks through the new paper-notation
  slots (`V_1`, `V_2`, `tilde_v_N`).

Issues [\#141](https://github.com/gregfaletto/fetwfePackage/issues/141)
and [\#146](https://github.com/gregfaletto/fetwfePackage/issues/146).

## Version 1.11.7 (2026-05-26)

### New features

- The `covs` argument on
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now accepts a one-sided formula in addition to the long-standing
  character vector. Both forms produce identical fits:

  ``` r

  fetwfe(..., covs = c("x1", "x2"))   # existing
  fetwfe(..., covs = ~ x1 + x2)       # new
  ```

  Mirrors the convention used by `did::att_gt(xformla = ...)`. Only
  additive bare variable names are supported in the formula form (e.g.,
  `~ x1 + x2 + x3`); interactions (`x1:x2`, `x1 * x2`) and
  [`I()`](https://rdrr.io/r/base/AsIs.html) transformations are rejected
  with a clear pointer to compute derived variables in the data frame
  first. Issue
  [\#28](https://github.com/gregfaletto/fetwfePackage/issues/28).

## Version 1.11.6 (2026-05-26)

### New features

- [`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md),
  `plot.etwfe()`,
  [`plot.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.betwfe.md)
  are new S3 methods returning a `ggplot` object for either event-study
  coefficients (default; `type = "event_study"`, preserving the pre-PR
  behavior of the predecessor event-study-only `plot.<class>` methods)
  or per-cohort ATTs (`type = "catt"`). Mirrors the visualization style
  of
  [`did::ggdid()`](https://bcallaway11.github.io/did/reference/ggdid.html)
  from the Callaway-Sant’Anna `did` package, giving users a single-call
  route from fitted object to publication-ready visualization. For the
  bridge-penalty estimators (`fetwfe` / `betwfe`) in the CATT view,
  points are shape- and color-coded by whether the bridge penalty left
  the cohort’s ATT nonzero (`selected = TRUE`) or zeroed it
  (`selected = FALSE`); for `etwfe` (no selection), styling is uniform.
  `ggplot2` is required (Suggests dependency) – the helper stops with an
  actionable message if missing. `twfeCovs` is not supported by this PR
  (see [\#58](https://github.com/gregfaletto/fetwfePackage/issues/58)
  for the broader treatment of `twfeCovs` class methods). Closes
  [\#29](https://github.com/gregfaletto/fetwfePackage/issues/29).

## Version 1.11.5 (2026-05-26)

### New features

- [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  fits now include an event-study preview block alongside the existing
  ATT and CATT blocks, surfacing per-event-time treatment-effect
  estimates in the routine display. The block uses the same snake_case
  column convention as `eventStudy(result)` (`event_time`, `n_cohorts`,
  `estimate`, `se`, `ci_low`, `ci_high`, `p_value`). Truncation is
  controlled by a new `max_event_times` argument (defaulting to
  `getOption("<class>.max_event_times", 10)` for
  [`print()`](https://rdrr.io/r/base/print.html) and 20 for
  [`summary()`](https://rdrr.io/r/base/summary.html)), parallel to the
  existing `max_cohorts` knob.
  [`summary()`](https://rdrr.io/r/base/summary.html) results also carry
  a new `event_study` field between `catt` and `model_info`. The
  event-study is computed on demand (no fit-time cache); if
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  would error on the fitted object (no realistic configuration currently
  triggers this), the block is silently omitted rather than crashing the
  display. `twfeCovs` is unaffected –
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  does not support it. Issue
  [\#138](https://github.com/gregfaletto/fetwfePackage/issues/138).

## Version 1.11.4 (2026-05-26)

### New features

- [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  results now expose an `$internal` list containing the design-machinery
  slots (`X_ints`, `y`, `X_final`, `y_final`, `calc_ses`), matching the
  structure
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  already provided. Downstream consumers can now use a single canonical
  access path (`result$internal$<slot>`) across all four estimator
  classes. The same slots remain available at top level (e.g.,
  `result$X_ints`) for backward compat with existing user scripts; no
  scripts are broken by this change. Issue
  [\#144](https://github.com/gregfaletto/fetwfePackage/issues/144).

## Version 1.11.3 (2026-05-26)

### Defensive improvements

- [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md)
  (`R/broom_methods.R`) now reports the missing column name when its
  input is missing a required column, parallel to the guard added to
  [`tidy.cohortStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.cohortStudy.md)
  in 1.11.1. Previously a user-mutated `eventStudy` frame produced a
  cryptic “arguments imply differing number of rows” error from
  [`data.frame()`](https://rdrr.io/r/base/data.frame.html); now the
  failure localizes to “tidy.eventStudy(): input is missing required
  columns: …”. Required columns: `event_time`, `n_cohorts`, `estimate`,
  `se`, `p_value`. CI columns (`ci_low`, `ci_high`) are NOT required —
  this method computes its own CIs from `estimate +/- z * se`. Issue
  [\#151](https://github.com/gregfaletto/fetwfePackage/issues/151).

## Version 1.11.2 (2026-05-26)

### Defensive improvements

- The five cluster-sandwich quadratic-form floor sites in the variance
  machinery (PR
  [\#111](https://github.com/gregfaletto/fetwfePackage/issues/111), item
  9; the count was six before PR
  [\#118](https://github.com/gregfaletto/fetwfePackage/issues/118)
  consolidated `getCohortATTsFinalOLS()` into `getCohortATTsFinal()`)
  now layer a two-tier diagnostic on top of the existing `max(., 0)`
  floor: a [`warning()`](https://rdrr.io/r/base/warning.html) fires when
  the quadratic form is more negative than `-1e-10` (clearly outside
  floating-point noise) and a
  [`stop()`](https://rdrr.io/r/base/stop.html) fires when it is more
  negative than `-1` (catastrophic; outside any plausible SE-squared
  magnitude in difference-in-differences applications). On
  well-conditioned data the behavior is unchanged. The diagnostic
  surfaces latent bugs that would previously have silently produced
  `SE = 0`. Issue
  [\#139](https://github.com/gregfaletto/fetwfePackage/issues/139).

## Version 1.11.1 (2026-05-25)

### New features

- `cohortStudy(result)` is a new function-style accessor for per-cohort
  average treatment effects, parallel to
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md).
  It returns the same information available via `result$catt_df` in a
  discoverable function with its own help page
  ([`?cohortStudy`](https://gregfaletto.github.io/fetwfePackage/reference/cohortStudy.md)).
  Use `tidy(cohortStudy(result))` (with `broom` loaded) for broom-shape
  output suitable for `modelsummary` and similar consumers. The returned
  object carries class `c("cohortStudy", "catt_df", "data.frame")`: the
  `cohortStudy` class dispatches
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html); the
  `catt_df` class preserves the helpful-error layer for pre-1.11.0
  column-name access; the `data.frame` base preserves the standard
  data-frame methods.

## Version 1.11.0 (2026-05-25)

### Breaking changes

- The columns of `result$catt_df` have been renamed to a snake_case
  convention that matches the columns of `eventStudy(result)`:

  | Old name       | New name   |
  |----------------|------------|
  | `Cohort`       | `cohort`   |
  | `Estimated TE` | `estimate` |
  | `SE`           | `se`       |
  | `ConfIntLow`   | `ci_low`   |
  | `ConfIntHigh`  | `ci_high`  |
  | `P_value`      | `p_value`  |

  The `selected` column (`fetwfe` / `betwfe` only) is unchanged. Broom
  output via `tidy(result)` is also unchanged (still broom-style:
  `estimate`, `std.error`, `statistic`, `p.value`, `conf.low`,
  `conf.high`).

  Update existing code that references
  `result$catt_df[["Estimated TE"]]` etc. The `catt_df` now carries S3
  class `c("catt_df", "data.frame")` and provides helpful-error methods
  on `[[`, `$`, `[` that intercept the old column names and point to the
  new name — so most migration friction surfaces as an actionable
  [`stop()`](https://rdrr.io/r/base/stop.html) rather than a silent
  `NULL`. Standard data-frame operations
  ([`print()`](https://rdrr.io/r/base/print.html),
  [`head()`](https://rdrr.io/r/utils/head.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`dim()`](https://rdrr.io/r/base/dim.html), row indexing) all dispatch
  through to `data.frame` methods unchanged. NSE access (dplyr / ggplot
  / subset) strips the `catt_df` class as usual and surfaces the
  standard “object not found” error.

  The cosmetic side of the rename: column headers in the
  [`print()`](https://rdrr.io/r/base/print.html) /
  [`summary()`](https://rdrr.io/r/base/summary.html) CATT preview blocks
  now appear in snake_case. The snapshot tests in
  `tests/testthat/_snaps/print-method-snapshot.md` have been
  re-recorded.

## Version 1.10.1 (2026-10-31)

CRAN release: 2026-11-20

- Changed the tests that compared two separately computed results
  exactly to compare them at the default tolerance instead. Intel MKL
  BLAS does not guarantee bitwise-identical results across runs, and two
  of these comparisons failed the CRAN MKL check. No change to the
  package’s code
  ([\#541](https://github.com/gregfaletto/fetwfePackage/issues/541)).

## Version 1.10.0 (2026-05-21)

CRAN release: 2026-05-23

- CRAN release. Version 1.10.0 is the first CRAN release since 1.5.0; it
  consolidates the 1.5.1-1.9.33 development series documented in the
  entries below and introduces no new code beyond 1.9.33. The changes
  most likely to matter when upgrading from the 1.5.0 CRAN release:
  - **Behavior change.** Version 1.9.1 corrected the internal
    variance-component estimator, which had collapsed the unit-level
    variance component to nearly zero and degenerated the GLS weighting
    step. Both standard errors and point estimates shift after
    upgrading; see the 1.9.1 entry for details.
  - New functionality:
    [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
    with [`plot()`](https://rdrr.io/r/graphics/plot.default.html)
    methods (1.7.0); broom
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) /
    [`glance()`](https://generics.r-lib.org/reference/glance.html) /
    [`augment()`](https://generics.r-lib.org/reference/augment.html)
    methods (1.9.0); an experimental cluster-robust
    `se_type = "cluster"` option (1.6.0); the `allow_no_never_treated`
    argument (1.5.6); per-cohort `P_value` and `selected` columns
    (1.5.5).
  - Additional standard-error and correctness fixes (1.8.0,
    1.9.2-1.9.13), extensive internal hardening, and documentation and
    vignette updates.

## Version 1.9.33 (2026-05-20)

- Replaced the remaining
  [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  examples (the four estimators’ help-page examples and the package’s
  quick-start example) with
  [`bacondecomp::castle`](https://rdrr.io/pkg/bacondecomp/man/castle.html)
  examples, matching the main vignette; fixed a stale citation year in
  the package documentation.

## Version 1.9.32 (2026-05-20)

- Replaced the main vignette’s flagship empirical example: the
  [`bacondecomp::divorce`](https://rdrr.io/pkg/bacondecomp/man/divorce.html)
  analysis (on which FETWFE selects a null under the corrected variance
  estimator, on a rank-deficient panel) is replaced by a
  [`bacondecomp::castle`](https://rdrr.io/pkg/bacondecomp/man/castle.html)
  analysis of castle-doctrine laws and homicide, which yields a
  non-null, literature-consistent result. The vignette’s simulated
  example now also generates and uses time-invariant covariates.
  Vignette content only; no change to package behavior.

## Version 1.9.31 (2026-05-20)

- Corrected the documented output column names for
  [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  and
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md):
  their `@return` and `@param` blocks listed `time` / `unit` / `y`, but
  the converters produce `time_var` / `unit_var` / `response` (the
  `out_names` defaults). Documentation fix only; no change to either
  function’s behavior.

## Version 1.9.30 (2026-05-20)

- Documentation and cleanup sweep from the 2026-05-19 internal review:
  documented the `cohort_times` slot in the
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  return value; documented the `se_type` argument in the four internal
  `*_core` functions; extended the documentation-slot-parity test to
  cover
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md),
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md);
  corrected a misleading factor-encoding comment in `processFactors()`;
  removed a redundant cohort-count assertion in `prep_for_etwfe_core()`;
  and fixed two stale function names in `cran-comments.md`.
  Documentation and cleanup only; no user-facing behavior change.

## Version 1.9.29 (2026-05-20)

- Added regression-test coverage for four code paths flagged by the
  2026-05-19 internal review: `processCovs` first-period covariate
  broadcasting when unit IDs are not already in sorted order,
  cluster-robust standard errors on auto-truncated (all-treated) panels
  for
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  [`augment()`](https://generics.r-lib.org/reference/augment.html)
  row-order invariance after first-period-treated units are
  auto-dropped, and the `getCohortATTsFinal()` `psi_mat` row-count
  contract across the OLS and bridge calling conventions. Test-only; no
  user-facing behavior change.

## Version 1.9.28 (2026-05-19)

- Consolidated three small shared helpers across the estimator cores
  into `R/utility.R` (GitHub
  [\#119](https://github.com/gregfaletto/fetwfePackage/issues/119),
  follow-up to
  [\#118](https://github.com/gregfaletto/fetwfePackage/issues/118)): the
  4-way
  [`grpreg::gBridge`](https://pbreheny.github.io/grpreg/reference/gBridge.html)
  dispatch + lambda-path diagnostic block (formerly duplicated across
  `R/fetwfe_core.R` and `R/betwfe_core.R`), the treat-index /
  treat-interaction-index computation block (formerly across all three
  `*_core.R` files), and the cohort-count rank-condition check (formerly
  across `R/fetwfe.R` and `R/twfeCovs.R`). Pure internal refactor with
  one minor user-visible change:
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)’s
  warning / stop message under the cohort-count rank condition now uses
  the stronger “the design matrix is rank-deficient” wording that
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  always used, converging on the mathematically accurate form.

## Version 1.9.27 (2026-05-19)

- Unified the internal `getCohortATTsFinal()` and previously-separate
  `getCohortATTsFinalOLS()` helpers in `R/variance_machinery.R` into a
  single function controlled by the existing `fused` flag plus a new
  required `include_selected` argument (GitHub
  [\#118](https://github.com/gregfaletto/fetwfePackage/issues/118)).
  Pure internal refactor: cohort-ATT point estimates, SEs, p-values, and
  confidence intervals are byte-identical for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  on every existing test fixture. Reduces ~140 LOC of duplication and
  consolidates the surface area for future variance-estimator fixes.

## Version 1.9.26 (2026-05-19)

- Fixed four roxygen-comment typos surfaced by the 2026-05-19 periodic
  code review (GitHub
  [\#115](https://github.com/gregfaletto/fetwfePackage/issues/115)):
  `#"` instead of `#'` on the
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  docstrings in `R/gen_data.R`, and an unmatched backtick before
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  in the
  [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  and
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  descriptions in `R/convert_dfs.R`. The latter fix restores correct
  inline-code rendering in `man/attgtToFetwfeDf.Rd` and
  `man/etwfeToFetwfeDf.Rd`; the former is a latent typo that roxygen2
  happened to parse around.

## Version 1.9.25 (2026-05-19)

- Reorganized the `R/` source tree so each file’s contents match its
  name (GitHub
  [\#82](https://github.com/gregfaletto/fetwfePackage/issues/82)). Pure
  file-move refactor: zero behavior change, NAMESPACE unchanged, all
  1909 tests pass. Specifically:
  - Renamed `R/ols_calcs.R` to `R/variance_machinery.R` (via `git mv`)
    and consolidated the FETWFE-side variance helpers (`getTeResults2`,
    `getPsiRFused`, `getSecondVarTermDataApp`, `getCohortATTsFinal`)
    that previously lived in `R/fetwfe_core.R` so all OLS- and
    FETWFE-side variance machinery now shares one home.
  - Created `R/design_matrix.R` for design-matrix construction
    (`prepXints`, `processCovs`, `processFactors`, `addDummies`,
    `generateFEInts`, `genTreatInts`, `genXintsData`,
    `genTreatVarsRealData`) - moved from `R/etwfe_core.R`.
  - Created `R/fusion_transforms.R` for the five fusion-transform matrix
    generators (`transformXintImproved`, `untransformCoefImproved`,
    `genBackwardsFusionTransformMat`,
    `genBackwardsInvFusionTransformMat`,
    `genInvTwoWayFusionTransformMat`, and
    `genFullInvFusionTransformMat`) - moved from `R/fetwfe_core.R` and
    `R/core_funcs.R`.
  - Split `R/gen_funcs.R` into three smaller files: `R/gen_coefs.R`
    (coefficient generators + truth extraction: `genCoefs`,
    `genCoefsCore`, `getTes`, `getActualCohortTes`), `R/gen_data.R`
    (data simulation pipeline: `simulateData`, `simulateDataCore`), and
    `R/sim_helpers.R` (internal sim helpers).
  - Moved
    [`etwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeWithSimulatedData.md)
    from `R/etwfe_core.R` to `R/fetwfe.R`, alongside
    [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
    itself (matching the pattern of `betwfeWithSimulatedData` co-located
    with `betwfe_core`, etc.).
  - Moved `prep_for_etwfe_core()` from `R/etwfe_core.R` to
    `R/core_funcs.R` (alongside its sibling
    `prep_for_etwfe_regression()`).
  - Moved the shared input-validator helpers
    `.collect_etwfe_input_violations()` and `.format_input_violations()`
    from `R/etwfe_core.R` to `R/utility.R` (co-located with
    `.truncate_violations()`).
  - `R/etwfe_core.R` and `R/fetwfe_core.R` now contain only their
    namesake `_core` estimator plus the corresponding input validator
    (and, for fetwfe, `getBetaBIC`).

## Version 1.9.24 (2026-05-19)

- Reconciled three strict-vs-lenient validator inconsistencies (GitHub
  [\#109](https://github.com/gregfaletto/fetwfePackage/issues/109),
  follow-up to
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84) item
  12):
  - **`lambda.max` (Case 1)**: Tightened the inner `fetwfe_core` check
    from `lambda.max >= 0` to `lambda.max > 0` to match the outer
    `checkFetwfeInputs` invariant. No user-visible behavior change — the
    inner check is downstream of the outer and was effectively dead code
    (any caller already validated `> 0` via the entry point).
  - **`sig_eps_c_sq = 0` (Case 2)**: Loosened
    [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
    (and its inner helper `testGenRandomDataInputs()`) to accept
    `sig_eps_c_sq = 0`, matching the validator surface used by
    [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
    /
    [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
    /
    [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
    /
    [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).
    Methodologically, `sig_eps_c_sq = 0` yields a panel with no
    unit-level random effects (`rnorm(N, sd = 0) = rep(0, N)`).
    Backward-compatible additive change — previously-rejected inputs are
    now accepted.
  - **`R >= 2` (Case 3)**: Tightened the upstream `R >= 1` checks at
    `R/core_funcs.R::check_etwfe_core_inputs` and
    `genFullInvFusionTransformMat` to `R >= 2`, matching the user-facing
    helpful-error check at `R/etwfe_core.R:1127` (“Only one treated
    cohort detected…”). No user-visible behavior change — `R = 1` was
    already rejected with a clearer message downstream.
    Single-treated-cohort support (R = 1) is filed separately as
    [\#112](https://github.com/gregfaletto/fetwfePackage/issues/112).

## Version 1.9.23 (2026-05-19)

- Closes out the remaining items of GitHub
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84) (the
  2026-05-17 periodic code review) in one bundled PR: 11 items across
  three categories (test coverage, defensive guards, and performance).
  Internal changes only; no public-API drift.

  - **Test coverage** (items 1, 3, 5, 6, 7): closes 5 untested-path
    gaps.
    [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
    now has direct coverage on auto-truncated panels; the q \>= 1
    ridge-regime `att_se = NA` contract has tightened assertions
    covering `att_p_value`, `catt_ses`, and the CI columns of `catt_df`;
    `augment.<class>()` is now exercised with both `se_type = "cluster"`
    and `indep_counts`-bearing fits; and the end-to-end REML +
    cluster-SE pipeline is verified non-conflicting on a single fit.

  - **Defensive guards** (items 8, 9, 10): defense-in-depth additions to
    catch future refactor regressions. (1) `.select_att_branch()`’s
    etwfe/twfeCovs unconditional SE-non-NA guard is now gated on
    `calc_ses` (today only `q >= 1` produces `calc_ses = FALSE`, but the
    gate hardens against a future code path that routes a
    `calc_ses = FALSE` non-bridge fit through the indep-counts
    branch). (2) The 6 cluster-sandwich quadratic-form computation sites
    now floor at zero (`max(quad_form, 0)`); the Liang-Zeger sandwich is
    PSD in exact arithmetic, but the `rowsum`-based meat aggregation
    could in principle round a near-zero form to a tiny negative, which
    would NaN downstream
    [`sqrt()`](https://rdrr.io/r/base/MathFun.html)s. (3)
    `.compute_cluster_robust_sandwich()` now `tryCatch`-es the
    `solve(crossprod(X_S_centered))` call to surface the same “Gram
    matrix corresponding to selected features is not invertible” message
    as `getGramInv()` rather than a raw Lapack “system is exactly
    singular” trace.

  - **Performance** (items 15, 16, 18): (1) `processCovs()` (the
    covariate-cleanup helper called by every estimator entry point) is
    vectorized. The old per-unit nested-loop pattern was O(N^2 \* T \*
    d); the rewrite uses a single first-period slice +
    `rep(..., each = T)` broadcast, dropping the cost to O(N \* T \* d).
    Output is bit-identical on the standard test fixtures. (2)
    `.estimate_variance_and_gls()` now computes `Omega^(-1/2)` via a
    closed-form spectral decomposition
    (`Omega = sig_eps_sq * I_T + sig_eps_c_sq * J_T` has eigenvalue
    `sig_eps_sq + T * sig_eps_c_sq` on `span(1_T)` and `sig_eps_sq` on
    its orthogonal complement) instead of `expm::sqrtm(solve(Omega))`.
    The closed form is exact up to floating-point and eliminates the
    runtime `expm` dependency; `expm` moves from `Imports:` to
    `Suggests:` (it’s still used for the numerical-equivalence test).

    3.  `.compute_cluster_robust_sandwich()`’s N-loop is replaced with a
        vectorized [`rowsum()`](https://rdrr.io/r/base/rowsum.html) +
        [`crossprod()`](https://rdrr.io/r/base/crossprod.html) assembly,
        equivalent to the pre-rewrite loop bit-for-bit modulo
        floating-point summation order.

  Items 2 (test coverage already provided), 12 (deferred as GitHub
  [\#109](https://github.com/gregfaletto/fetwfePackage/issues/109)), and
  17 (deferred as GitHub
  [\#110](https://github.com/gregfaletto/fetwfePackage/issues/110),
  pending benchmark) were scoped out of this PR. Items 4, 11, 13, 14
  shipped previously (PRs
  [\#108](https://github.com/gregfaletto/fetwfePackage/issues/108),
  [\#105](https://github.com/gregfaletto/fetwfePackage/issues/105),
  [\#106](https://github.com/gregfaletto/fetwfePackage/issues/106),
  [\#107](https://github.com/gregfaletto/fetwfePackage/issues/107)).

## Version 1.9.22 (2026-05-19)

- [`tidy.FETWFE_tes()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.FETWFE_tes.md)
  now accepts `conf.int` and `conf.level` arguments for broom-convention
  parity with the sibling
  [`tidy.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.fetwfe.md),
  `tidy.etwfe()`,
  [`tidy.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.betwfe.md),
  and
  [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md)
  methods. Defaults are `conf.int = TRUE` (preserves pre-fix output —
  NA-valued `conf.low` / `conf.high` columns included) and
  `conf.level = 0.95`. When `conf.int = FALSE`, the CI columns are
  omitted entirely. `conf.level` is validated but unused (there is no
  sampling distribution for a population truth). GitHub
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84) item
  14.

## Version 1.9.21 (2026-05-19)

- Added compact `print` methods for `FETWFE_simulated` (output of
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md))
  and `FETWFE_coefs` (output of
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)).
  Pre-fix, `print(simulateData(...))` fell through to `print.list` and
  dumped the full `N*T x p` design matrix — potentially hundreds of MB
  for medium-sized panels. The new methods print a compact dimensions
  summary (N, T, R, d, p, cohort sizes, noise variances for
  `FETWFE_simulated`; R, T, d, beta length, theta sparsity, seed for
  `FETWFE_coefs`). Live behavior is unchanged for everything except the
  printed output. GitHub
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84) item
  13.

## Version 1.9.20 (2026-05-19)

- User-facing input-validation error messages for the four estimator
  entry points
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
  are now actionable instead of cryptic (GitHub
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84), item
  11). The legacy `Error: is.character(time_var) is not TRUE` family
  produced by [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) is
  replaced with a named, multi-line
  [`stop()`](https://rdrr.io/r/base/stop.html) message of the form
  `Invalid inputs:\n - <arg>: <expected>; got <received>`, where ALL
  malformed args are collected on a single call so the user sees every
  violation at once instead of one error round-trip per arg. Two new
  internal helpers in `R/etwfe_core.R` —
  `.collect_etwfe_input_violations()` and `.format_input_violations()` —
  absorb the collect-and-render plumbing; `checkEtwfeInputs()` and
  `checkFetwfeInputs()` (the latter at `R/fetwfe_core.R`) became thin
  wrappers around them. Per-arg failures cascade within an arg (the
  first failure in an arg’s check chain short-circuits — e.g.,
  `time_var %in% colnames(pdata)` isn’t run if `time_var` isn’t a
  length-1 character) but collect independently across args. NULL inputs
  are handled cleanly (`class(NULL) = "NULL"`, `length(NULL) = 0`
  interpolate fine). The PR
  [\#103](https://github.com/gregfaletto/fetwfePackage/issues/103)
  snapshot guardrail (which locked the legacy `is.foo() is not TRUE`
  strings) was deliberately re-blessed with the new helpful messages;
  the snapshot mechanism continues to lock the new contract against
  accidental drift. Internal validators (`check_etwfe_core_inputs()`,
  `prepXints()`) were intentionally left as terse
  [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html)s — they check
  post-prep invariants, not user input. Item 12 of
  [\#84](https://github.com/gregfaletto/fetwfePackage/issues/84)
  (strict-vs-lenient reconciliations: `lambda.max >= 0` vs `> 0`;
  `sig_eps_c_sq = 0`; `R >= 1` vs `R >= 2`) is deferred to a follow-up
  since it involves API-behavior decisions rather than UX wording.

## Version 1.9.19 (2026-05-19)

- Internal consolidation of the input/output pipeline shared by the four
  public estimator entry points
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (GitHub
  [\#79](https://github.com/gregfaletto/fetwfePackage/issues/79)). Two
  new internal helpers in `R/utility.R` — `.run_estimator_input_prep()`
  and `.select_att_branch()` — absorb the verbatim Steps 3-5 (input
  validation + auto-truncation + design-matrix prep) and Step 8 (“pick
  from in-sample vs indep ATT/SE/cohort-probs”) that were previously
  copy-pasted across the four entry points. The four caller-side
  rewrites trim ~250 LOC of duplication while leaving the eleven other
  steps (match.arg, original-covs capture, core call, rank-deficiency
  warning loop, p-value, output-list build, validator, class assignment)
  inline. No public API change; the snapshot guardrail from v1.9.18 (PR
  A, [\#103](https://github.com/gregfaletto/fetwfePackage/issues/103))
  confirms all four validators’ error messages remain byte-identical.
  The new helpers carry `@noRd` / `@keywords internal` and do not appear
  in the exported docs surface.

## Version 1.9.18 (2026-05-19)

- Internal refactor of `R/core_funcs.R::prep_for_etwfe_regression()`
  (GitHub
  [\#81](https://github.com/gregfaletto/fetwfePackage/issues/81)). The
  237-line god function is split into four named helpers —
  `.estimate_variance_and_gls()`, `.collapse_design_for_twfe_covs()`,
  `.append_ridge_rows()`, `.compute_cohort_probs()` — with the
  orchestrator reduced to an ~100-line sequence of helper calls. No
  public API change; all four caller sites (`fetwfe_core()`,
  `etwfe_core()`, `betwfe_core()`, `twfeCovs_core()`) continue to unpack
  the same 12-field result list. Four direct return-shape tests added in
  `tests/testthat/test-prep-helpers-81.R` to lock the helpers’ contracts
  against future drift.

## Version 1.9.17 (2026-05-19)

- Small consistency-and-cleanup bundle (GitHub
  [\#76](https://github.com/gregfaletto/fetwfePackage/issues/76)). Eight
  items:
  1.  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
      now returns an object with class `"twfeCovs"`, with minimal-stub
      `print.twfeCovs()` and `coef.twfeCovs()` methods to bring it into
      parity with the three sibling estimators (`fetwfe`, `etwfe`,
      `betwfe`). A new `R/twfeCovs_class.R` file holds these alongside a
      NULL doc stub. The class dispatcher in
      `.assert_estimator_object()` was extended to recognize `twfeCovs`.
      Live [`print()`](https://rdrr.io/r/base/print.html) and
      [`coef()`](https://rdrr.io/r/stats/coef.html) behavior is
      preserved exactly.
  2.  Three `augment.*` docstrings (for `fetwfe`, `etwfe`, `betwfe`)
      were rewritten to reflect the actual auto-trim + auto-sort
      behavior of `.augment_estimator_output()`. The pre-fix docstrings
      claimed the user must pre-trim and pre-sort; that has been wrong
      since
      [\#27](https://github.com/gregfaletto/fetwfePackage/issues/27).
      (3a) `checkEtwfeInputs()` `@title` now correctly references the
      `etwfe` / `betwfe` / `twfeCovs` functions (was: `fetwfe`).
  3.  Deleted the unused, internal `genInvFusionTransformMat()` helper.
      Confirmed zero callers before removal. (7a) Removed Test 4 from
      `tests/testthat/test-fetwfe-var2-fix.R`: its “hand-computed”
      reference reproduced the helper’s own loop structure
      step-for-step, so passing only confirmed the helper was
      self-consistent, not that it matched an independent target. Tests
      2 (Monte Carlo validation) and 3 (anti-regression) are the
      load-bearing var2 coverage. (7b) Demoted the tautological
      `.fitted + .resid == y` round-trip expectation in
      `tests/testthat/test-augment-treatment-parity.R` to a comment. The
      load-bearing row-order check is preserved. (8a) Dropped unused `p`
      argument from `getCohortATTsFinal()`. (8b) Dropped unused
      `psi_mat` and `tes` arguments from `getSecondVarTermDataApp()`,
      with corresponding test call-site updates. (8c) Dropped the dead
      `fused = FALSE` branch (and the `fused` argument) from
      `getSecondVarTermDataApp()`, along with the corresponding roxygen
      `@param fused` block and stale docstring sentence about the
      fused-only restriction.
- The issue’s Item 5 (NULL-alpha defensive fix in `tidy.*`) was surveyed
  and skipped: the post-#85 constructor validators catch NULL `alpha`
  before any `tidy.*()` method runs, so the proposed defensive default
  would be unreachable. See `.plans/cleanup-bundle-76/PLAN.md` Decision
  D7 for the full trace.

## Version 1.9.16 (2026-05-18)

- Extracted two micro-helpers to `R/utility.R` and standardized one
  threshold convention (GitHub
  [\#83](https://github.com/gregfaletto/fetwfePackage/issues/83)):
  1.  `.cohort_block_inds(r, R, first_inds, num_treats)` replaces 6
      inline
      `first_ind_r <- first_inds[r]; last_ind_r <- if (r < R) ... else num_treats`
      constructions across `R/core_funcs.R`, `R/fetwfe_core.R`,
      `R/gen_funcs.R`, and `R/ols_calcs.R`.
  2.  `.multinomial_cov(probs)` replaces 3 inline
      `Sigma_pi_hat <- -outer(probs, probs); diag(...) <- probs * (1 - probs)`
      blocks across `R/fetwfe_core.R`, `R/ols_calcs.R`, and
      `R/event_study.R`.
  3.  `R/core_funcs.R`’s 4 occurrences of `10^(-6)` replaced with `1e-6`
      to match the rest of the package (bit-identical value; pure
      cosmetic). No user-visible behavior change.

## Version 1.9.15 (2026-05-18)

- Consolidated the cluster-robust sandwich assembly across 4 call sites
  (`getCohortATTsFinalOLS`, `getCohortATTsFinal`,
  `.event_study_etwfe_betwfe`, `.event_study_fetwfe`) into a single
  internal helper `.assemble_cluster_robust_sandwich()` in
  `R/ols_calcs.R`. No user-visible behavior change; the sandwich matrix
  and `treat_block_mask` outputs are bit-identical to v1.9.14. The
  consolidation reduces the drift surface that produced the v1.9.5
  `10e-6` threshold typo
  ([\#56](https://github.com/gregfaletto/fetwfePackage/issues/56)) from
  4 sites to 1. Resolves
  [\#78](https://github.com/gregfaletto/fetwfePackage/issues/78).

## Version 1.9.14 (2026-05-18)

- Refactored the four “no features selected” early-exit blocks in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (intercept-only and no-treatment cases for each estimator) to share a
  single internal helper `.build_selected_out_result()` in
  `R/core_funcs.R`. No user-visible behavior change: the return-list
  shape, field ordering, and values are byte-identical to v1.9.13. The
  consolidation eliminates a 4-way drift surface that produced 9 stale
  `q < 1` references in v1.9.5
  ([\#56](https://github.com/gregfaletto/fetwfePackage/issues/56)).
  Resolves
  [\#80](https://github.com/gregfaletto/fetwfePackage/issues/80).

## Version 1.9.13 (2026-05-18)

- Tightened `idCohorts()`’s panel-balance check to catch units with the
  right row count but duplicate or missing time periods (GitHub
  [\#75](https://github.com/gregfaletto/fetwfePackage/issues/75)). A
  unit with rows at times `(1, 2, 2)` and `T = 3` previously passed
  silently, causing a confusing downstream failure in `processCovs()`.
  The new check requires both `nrow == T` and exact time coverage; the
  violation message includes both counts. The parallel balance check in
  `processCovs()` (defense-in-depth) is tightened to match.

## Version 1.9.12 (2026-05-18)

- Fixed a silent bug in `betwfe(..., add_ridge = TRUE)` (GitHub
  [\#74](https://github.com/gregfaletto/fetwfePackage/issues/74)): the
  L2 ridge augmentation rows were applied in the FETWFE fusion-transform
  basis (`D_inverse`) instead of the identity basis BETWFE requires.
  Default-off, but affected users who set `add_ridge = TRUE` to escape
  rank-deficient designs. Also made `is_fetwfe` a required argument in
  the internal `prep_for_etwfe_regression()` helper so the same bug
  class cannot recur silently.

## Version 1.9.11 (2026-05-18)

- Refactored the three `print.<class>` / `summary.<class>` /
  `print.summary.<class>` method bodies (across
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md))
  to share three new internal helpers in `R/class_helpers.R`. Output is
  byte-identical to v1.9.10 (locked by the snapshot guardrail added in
  PR [\#90](https://github.com/gregfaletto/fetwfePackage/issues/90)).
  Resolves
  [\#77](https://github.com/gregfaletto/fetwfePackage/issues/77).

## Version 1.9.10 (2026-05-17)

- Fixed a cross-method consistency bug in
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  (GitHub
  [\#73](https://github.com/gregfaletto/fetwfePackage/issues/73)): the
  function previously reported finite SEs and p-values for `q >= 1` fits
  even though the corresponding
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  objects correctly return `att_se = NA` in that regime (the bridge
  oracle property is required for the model-based SEs). After this fix,
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  propagates the fit’s `calc_ses` status: when the fit has no valid SEs,
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  returns NA SEs and NA p-values, matching the parent object’s contract.
  The point estimates remain valid (and finite) in both regimes. Same
  fix applies under `se_type = "cluster"`.
- Added internal method-entry preconditions for cross-class consumers
  (`eventStudy`, `augment`, `tidy`, `glance`, `plot`, `coef`). Each such
  method now re-validates the input fitted object before computing on
  it, catching hand-modified or programmatically-malformed inputs early
  with a clear error message. Foundation PR beta of three (with
  Foundation alpha
  [\#85](https://github.com/gregfaletto/fetwfePackage/issues/85) already
  shipped and Foundation gamma
  [\#87](https://github.com/gregfaletto/fetwfePackage/issues/87)
  drift-sentinel subagent queued). Resolves GitHub
  [\#86](https://github.com/gregfaletto/fetwfePackage/issues/86).

## Version 1.9.9 (2026-05-17)

- Added internal constructor validators for each estimator class
  (`fetwfe`, `etwfe`, `betwfe`, `twfeCovs`). Each entry-point function
  now runs `.validate_<class>(out)` immediately before class assignment.
  The validators encode the documented cross-slot contracts: slot
  inventory (matches `@return` docs), SE consistency (if `calc_ses` is
  FALSE then `att_se` and `catt_ses` must all be NA), selection
  consistency (`att_selected` iff `att_hat != 0` for the classes that
  have it), p-value NA-derivation, catt_df shape, cohort-probability
  structural sanity, beta_hat / y / X_ints dimensions, lambda
  monotonicity (for the bridge estimators), and type sanity. Resolves
  GitHub [\#85](https://github.com/gregfaletto/fetwfePackage/issues/85).
  This is the first of three foundation PRs (with
  [\#86](https://github.com/gregfaletto/fetwfePackage/issues/86)
  method-entry preconditions and
  [\#87](https://github.com/gregfaletto/fetwfePackage/issues/87)
  drift-sentinel subagent) designed to prevent the drift class that
  produced multiple recent cleanup PRs.
- No public API change. No behavior change on well-formed objects: the
  validators only fire if an object would be malformed (which currently
  cannot happen via the public estimator path; verified empirically
  against q in {0.5, 1, 2} and the all-zero-theta fallback). Shared
  contract-checking helpers live in `R/class_helpers.R`; the per-class
  validators live in `R/<class>_class.R` (or `R/twfeCovs.R` for twfeCovs
  pending a class file in
  [\#76](https://github.com/gregfaletto/fetwfePackage/issues/76)).

## Version 1.9.8 (2026-05-16)

- Documentation sweep: refreshed `@return` blocks on
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md),
  and their `*WithSimulatedData()` wrappers to match current slot
  inventories (slots added since v1.5.5 / v1.7.0 / v1.9.0 were missing
  from the docs). Also added the `theta_hat` sub-slot to the `internal`
  listing for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md).
  Added `@examples` blocks to
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  (the other public estimator entry points already had them). Removed
  copy-paste references to a bridge-penalty `q` parameter from
  `twfeCovs.R` and `etwfe_core.R` docs (neither function takes a `q`
  argument; both are pure OLS). Removed a self-referential
  `@inheritParams getTeResults2` line from `getTeResults2`’s own
  documentation block. Cleaned up `etwfe_core()` and `twfeCovs_core()`
  `@return` blocks, which previously listed bridge-only slots
  (`theta_hat`, `lambda.*`) those functions never return. Updated a
  stale mock value in `test-class-helpers.R` (`se_type = "standard"` →
  `"default"` to mirror the live
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) choice).
  Resolves GitHub
  [\#55](https://github.com/gregfaletto/fetwfePackage/issues/55).
- [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
  and
  [`etwfeToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeToFetwfeDf.md)
  gain a `verbose = FALSE` argument; the previously-unconditional
  “Dropped N unit-period(s) treated in the first period” message is now
  gated on `verbose`. Default-silenced to match the project convention
  that non-interactive code paths should not emit console output without
  opt-in. Users who want the message back can call with
  `verbose = TRUE`.

## Version 1.9.7 (2026-05-16)

- Internal cleanup pass: dropped four unused parameters from internal
  helpers, removed one block of redundant self-validating assertions,
  and corrected a typo in an internal helper name. No public API
  changes; no behavior changes. Resolves GitHub
  [\#59](https://github.com/gregfaletto/fetwfePackage/issues/59).
- `idCohorts()` (`R/utility.R`) no longer accepts the unused `covs`
  argument. Two internal call sites updated.
- `genTreatVarsSim()` (`R/gen_funcs.R`) no longer accepts the unused `d`
  argument. One internal call site updated.
- `getPsiRUnfused()` (`R/ols_calcs.R`) no longer accepts the unused
  `gram_inv` argument. Three internal assertions on `gram_inv`
  dimensions were redundant with conditions already enforced upstream
  and have been removed. Two source call sites and two test call sites
  updated.
- `checkFetwfeInputs()` (`R/fetwfe_core.R`) no longer accepts the unused
  `nlambda` argument. Three call sites updated. `nlambda` itself remains
  unchanged on the public entry points
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
  where it is forwarded to `gBridge`.
- `getFirstInds()` (`R/utility.R`) no longer runs a block of assertions
  that re-derived its own closed-form formula and compared the result to
  itself. The first three assertions on the cardinality of `f_inds` are
  preserved.
- Renamed the internal helper `prep_for_etwfe_regresion` to
  `prep_for_etwfe_regression` (typo correction). The function is
  `@noRd`, not exported, so the rename is internal.

## Version 1.9.6 (2026-05-16)

- `R/utility.R::idCohorts()` now reports every malformed unit at once
  rather than stopping on the first. Previously a user with multiple
  malformed units had to fix one, re-run, hit the next stop, fix again,
  re-run — one error round-trip per bad unit. After this change, both
  the balance check (every unit must appear in exactly T periods) and
  the absorbing-state check (treatment, once 1, must stay 1) collect
  violations across the entire unit loop and produce a single grouped
  error message with all offending units listed alphabetically
  (lexicographically; the unit name column is required to be character).
  Listings over 20 entries per bucket are truncated with a trailing
  summary count. The error message wording starts with the canonical
  prefixes “Panel does not appear to be balanced” and “Treatment does
  not appear to be an absorbing state” so downstream grep-based
  consumers still match. The cohort-level stops at `R/utility.R:191-195`
  (“all units treated in the first period”) and `:211-214` are
  end-of-loop validation, not per-unit, and remain unchanged. Resolves
  GitHub [\#64](https://github.com/gregfaletto/fetwfePackage/issues/64).
  This was item 5 of
  [\#56](https://github.com/gregfaletto/fetwfePackage/issues/56),
  deferred from v1.9.5 because it changes user-visible error wording.

## Version 1.9.5 (2026-05-16)

- Small consistency cleanups surfaced by an internal code review;
  bundled as one PR. None of these fire under current package usage, but
  each is wrong on inspection and would bite a future refactor of the
  surrounding machinery. Resolves GitHub
  [\#56](https://github.com/gregfaletto/fetwfePackage/issues/56).
- (Item 1) `R/event_study.R::.assemble_event_study_df()` now calls the
  canonical `.compute_p_values()` helper (`R/utility.R:508`) rather than
  re-implementing the p-value computation inline. The previous inline
  form used `is.na(ses) | ses == 0` to mask NA / zero SEs; the canonical
  helper additionally masks negative SEs. The package’s own SE machinery
  never produces negative SEs (everything comes out of `sqrt(...)`), so
  on every code path users currently exercise the output is
  bit-identical. The change is a defensive alignment against future
  refactors of the SE machinery.
- (Item 2) `R/fetwfe_core.R::getSecondVarTermDataApp()` line 2022
  relaxes `stopifnot(length(sel_inds[[r]]) < length(sel_inds[[r-1]]))`
  to `<=`, matching the OLS analog at `R/ols_calcs.R:449`. Both
  assertions guard the same invariant; under the package’s standard
  cohort layout (`first_inds = getFirstInds(R, T)`) block sizes are
  strictly decreasing and both forms pass. Behavior unchanged on current
  usage; the relaxation is a no-op except for any future non-standard
  cohort layout.
- (Item 3) `R/ols_calcs.R::getSecondVarTermOLS()` line 465 changes the
  `Sigma_pi_hat`-degeneracy threshold literal from `10e-6` (= 1e-5) to
  `1e-6`. The previous literal reads naturally as `1e-6` to an R reader
  who hasn’t done the arithmetic; the change aligns the typed literal
  with that reading. The assertion is
  `stopifnot(sum(cohort_probs_overall) < 1 - eps)` and the change
  *loosens* the rejection band from width `1e-5` to width `1e-6`. The
  relaxed band is still well above floating-point precision, and the
  guard is unreachable in normal operation: under
  `allow_no_never_treated = TRUE` (default) the panel is auto-truncated
  so `sum(cohort_probs_overall) <= (N-1)/N`, with margin `>= 1/N` for
  `N >= 50`. The symmetric guard
  (`stopifnot(length(cohort_probs_overall) == R)` and
  `stopifnot(sum(cohort_probs_overall) < 1 - 1e-6)`) is added to the
  FETWFE analog `R/fetwfe_core.R::getSecondVarTermDataApp()`, which
  previously had no such guard.
- (Item 4) `R/utility.R::idCohorts()` panel-balance
  [`stop()`](https://rdrr.io/r/base/stop.html) message now has balanced
  parentheses. The previous message read
  `"Panel does not appear to be balanced (unit X does not have exactly T observations for T = 3"`
  — the open parenthesis after “balanced” was never closed. Cosmetic.
- One additional item from the same review — `idCohorts()` collects all
  malformed units rather than stopping on the first — is deferred to a
  follow-up because it changes user-visible error wording in a way that
  deserves its own framing.

## Version 1.9.4 (2026-05-16)

- Fixed a latent bug in
  [`augment.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.fetwfe.md)
  / `augment.etwfe()` /
  [`augment.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/augment.betwfe.md)
  (`R/broom_methods.R::.augment_estimator_output()`): when a user passed
  an un-trimmed panel that contained first-period- treated units (so the
  augment auto-trim path fired), the returned data frame silently
  dropped the `treatment` column. This was caused by augment assigning
  `data <- ret$df` from `idCohorts()`, which strips `treat_var` from its
  output (`R/utility.R:149`). The no-trim path (pre-trimmed input where
  `nrow(data) == nrow(X_ints)`) was unaffected — it preserved every user
  column. The fix keeps the unit-level filtering that `idCohorts()`
  performs but identifies the surviving units from `idCohorts()`’s
  output and filters the user’s original `data` directly, so the
  auto-trim path now preserves the `treatment` column and any other
  extra columns the user supplied (e.g., state names, panel IDs) —
  matching the no-trim path. Point estimates, standard errors, and the
  no-trim path are unchanged. Resolves GitHub
  [\#51](https://github.com/gregfaletto/fetwfePackage/issues/51).

## Version 1.9.3 (2026-05-16)

- Fixed a latent bug in two internal helpers — `.truncate_catt()`
  (`R/class_helpers.R`) and `.tidy_estimator_output()`
  (`R/broom_methods.R`) — both of which sorted `catt_df` rows via
  `order(catt_df$Cohort)`. The `Cohort` column is character, so R’s
  default [`order()`](https://rdrr.io/r/base/order.html) sorted
  lexicographically: `"10"` and `"11"` came before `"2"` and `"3"`. Two
  visible consequences on panels with ≥ 10 unique cohort adoption
  times: (a) `tidy.<class>()` row order was alphabetical rather than
  chronological; (b) `print.<class>()` and `summary.<class>()` (which
  call `.truncate_catt()` with `max_cohorts`) silently dropped the wrong
  cohorts — the *earliest* ones, treated as “later” alphabetically. Both
  helpers now use a composite key
  `order(suppressWarnings(as.numeric(.)), .)` that sorts numerically
  with a character tiebreak. Behavior on panels with ≤ 9 cohorts (every
  existing test fixture) is bit-identical to pre-fix. Resolves GitHub
  [\#53](https://github.com/gregfaletto/fetwfePackage/issues/53).

## Version 1.9.2 (2026-05-16)

- Fixed a bug in
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)’s
  standard-error calculation under partial selection. The internal
  `getPsiRUnfused()` helper was normalizing the weight vector `psi_r` by
  `k_sel` (the count of *selected* coefficients in a cohort’s treatment
  block) rather than `k_full` (the full block size). The cohort point
  estimate `cohort_tes[r] = mean(tes[first_ind_r:last_ind_r])` averages
  over the full block (unselected entries are exact zeros post-bridge),
  so the variance formula’s `psi_r` weighting targeted the wrong
  estimand whenever the bridge solver zeroed out some-but-not-all of a
  cohort’s coefficients. The bug violated BETWFE’s documented
  “asymptotically exact, non-conservative” SE promise. Effect on
  user-visible output: on panels with partial selection,
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)’s
  reported `catt_df$SE`, `catt_df$ConfIntLow`, `catt_df$ConfIntHigh`,
  and `catt_df$P_value` shift — per-cohort SEs shrink by factor
  `k_full / k_sel`. The overall `att_se` direction is counterintuitive:
  it can *grow*, because the corrected per-cohort CATT vector is more
  dispersed across cohorts than the pre-fix mean-over-selected-only
  version, and the `att_var_2` component is a quadratic form in cohort
  dispersion. Empirical magnitudes are ~2× shifts in either direction on
  representative partial-selection panels. Point estimates (`att_hat`,
  `catt_df$Estimated TE`) are unaffected. FETWFE, ETWFE, and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  are unaffected (FETWFE uses a different `psi_r` constructor; ETWFE and
  twfeCovs never partial-select). Users with `se_type = "cluster"` also
  see SEs shift on partial-selection BETWFE fits (the cluster-robust
  path uses the same `psi_r` weighting).

## Version 1.9.1 (2026-05-15)

- Fixed two coupled bugs in the internal variance-component estimator
  `estOmegaSqrtInv()` (`R/core_funcs.R`). The previous implementation
  used the within-estimator procedure of Pesaran (2015, §26.5.1)
  with: (a) a wrong-LHS in the alpha-hat residual formula that collapsed
  it to a constant across units, and (b) a copy-on-modify trap in the
  in-place X-demeaning loop that left `glmnet` fitting on un-demeaned X.
  Combined, these caused `sig_eps_c_sq_hat` to return as essentially
  zero (~1e-32) regardless of truth, which degenerated the GLS weighting
  step to the identity. Model-based standard errors for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  therefore treated clustered errors as i.i.d. whenever the user did not
  pre-supply `sig_eps_c_sq`. The estimator has been replaced by REML on
  the linear mixed-effects model `y ~ X + (1 | unit)` via
  [`lme4::lmer`](https://rdrr.io/pkg/lme4/man/lmer.html) (Bates,
  Maechler, Bolker, & Walker 2015; Patterson & Thompson 1971; Pinheiro &
  Bates 2000). REML is the standard procedure for variance components in
  random-intercept models, handles FETWFE’s design (with its
  time-invariant columns) natively, and aligns the implementation with
  the random-effects GLS framework the paper assumes.

  `lme4` has been added to `Suggests:` (not `Imports:`) and is gated by
  [`requireNamespace("lme4", quietly = TRUE)`](https://rdrr.io/r/base/ns-load.html).
  When the package is not installed and the user has not supplied
  `sig_eps_sq` / `sig_eps_c_sq` directly,
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  (and siblings) error with a clear message pointing at
  `install.packages("lme4")` or supplying the variance components
  manually.

  **User-visible impact: both standard errors and point estimates will
  shift after upgrade.** Reported SE values for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  will be larger on panels with substantial unit-level variance,
  reflecting clustered noise rather than i.i.d. noise. Point estimates
  will also shift, because the GLS weighting step — which was
  effectively a no-op under the bug — now actually re-weights the design
  matrix before the bridge regression. On the package’s flagship
  divorce-data example (`vignettes/vignette.Rmd`), the overall ATT
  changes from ~-1.84% to 0.00% with every cohort selected out under the
  corrected estimator (the previous value was an artifact of the bug
  preserving cohort 1970’s between-unit jump that should have been
  absorbed by the random intercept). The vignette has been updated
  accordingly. The paper’s empirical section will be updated in a
  forthcoming revision to the arXiv preprint.

  Users who supplied `sig_eps_sq` and `sig_eps_c_sq` manually are
  unaffected. Users using `se_type = "cluster"` get unchanged
  cluster-robust SEs (the cluster path doesn’t depend on
  `estOmegaSqrtInv`), but their point estimates still shift since the
  GLS-transformed regression is shared across SE methods.

  Resolves the bug surfaced in the May 2026 internal code review.

## Version 1.9.0 (2026-05-15)

- Added broom-package S3 methods
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) /
  [`glance()`](https://generics.r-lib.org/reference/glance.html) /
  [`augment()`](https://generics.r-lib.org/reference/augment.html) for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  /
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  /
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  outputs, plus
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) for the
  outputs of
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md),
  so users can pipe estimator output directly into `ggplot2` /
  `modelsummary` / `gt` workflows without reading the package class
  documentation.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns a
  long data frame with broom-standard columns (`term`, `estimate`,
  `std.error`, `statistic`, `p.value`, `conf.low`, `conf.high`; plus
  `selected` for `fetwfe` / `betwfe`), one row for the overall ATT and
  one per cohort.
  [`glance()`](https://generics.r-lib.org/reference/glance.html) returns
  a one-row model-level summary (13 columns for `fetwfe` / `betwfe`, 11
  for `etwfe` without the `lambda_star*` columns). `augment(x, data)`
  appends `.fitted` and `.resid` to the user-supplied panel and
  auto-trims first-period- treated units (the same drop the estimator
  applies internally during fitting), so the call works with either the
  original `pdata` passed to the estimator or a pre-trimmed panel.
  [`tidy.eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.eventStudy.md)
  accepts `conf.int` / `conf.level` for CI control. The estimator
  outputs gain six additive metadata slots — `y_mean`,
  `response_col_name`, `time_var`, `unit_var`, `treatment`, `covs` —
  populated at fit time and consumed by
  [`augment()`](https://generics.r-lib.org/reference/augment.html) (and
  a future [`predict()`](https://rdrr.io/r/stats/predict.html)) so users
  don’t have to re-pass any of them.
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  output gains a `cohort_times` slot (the simulator’s adoption-time
  labels, `2..(R+1)`) so
  [`tidy.FETWFE_tes()`](https://gregfaletto.github.io/fetwfePackage/reference/tidy.FETWFE_tes.md)
  labels cohorts the same way `tidy.<estimator>()` labels them on a
  fitted panel. Methods are registered via the
  [generics](https://cran.r-project.org/package=generics) package (added
  to `Imports:`); `broom` joins `Suggests:` for the vignette demo.
  Resolves
  [\#27](https://github.com/gregfaletto/fetwfePackage/issues/27).

## Version 1.8.0 (2026-05-13)

- Fixed an off-by-one index in the Jacobian construction inside the
  internal helper `getSecondVarTermDataApp()`, which backs FETWFE’s
  `att_var_2` — the cohort-probability variance component of the overall
  ATT standard error. The corrected formula uses the inner- loop /
  column-index marginal cohort probability per paper Theorem 6.3
  (`paper_arxiv.tex:2577-2592`). The same fix is applied to the parallel
  `.event_study_var2_fetwfe()` helper introduced in 1.7.0. **The
  reported `att_se` for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  shifts numerically**; the bug could either over- or under-estimate
  `att_var_2` depending on the joint structure of cohort probabilities
  and per-cohort ATT magnitudes. Observed magnitudes: ~30% underestimate
  on small simulated panels with unequal cohorts (Test 2 of the new test
  file); ~13% overestimate on the divorce-data example in the main
  vignette (which has `R = 12` cohorts with very unequal sizes); a few
  percent on near-uniform panels. The shift also propagates through
  `att_p_value` (computed from `att_se`) and through the event-study
  output
  ([`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  and
  [`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md)
  columns `se`, `ci_low`, `ci_high`, `p_value`). Empirical Monte Carlo
  validation against multinomial resampling of cohort probabilities
  confirms the corrected formula matches the true asymptotic variance to
  within MC noise (under 1% at 10k draws). The bug was masked in prior
  simulation studies because
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  uses a uniform cohort-probability prior, and the buggy and correct
  formulas are algebraically identical when all marginal cohort
  probabilities are equal.
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  are unaffected (their parallel `getSecondVarTermOLS()` did not have
  this bug). FETWFE cohort-level CATT SEs in `catt_df` are unaffected
  (they use only the regression-coefficient variance, not the cohort-
  probability variance). Closes
  [\#46](https://github.com/gregfaletto/fetwfePackage/issues/46).

## Version 1.7.0 (2026-05-13)

- Added an exported `eventStudy(x, alpha)` function and S3 methods
  [`plot.fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.fetwfe.md),
  `plot.etwfe()`,
  [`plot.betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/plot.betwfe.md)
  that compute and visualize pooled event-time treatment-effect
  estimates with confidence intervals. Pooling weights are
  sample-cohort-size weights (matching `did::aggte(type = "dynamic")`
  convention); the variance combines a regression-coefficient term and a
  cohort-probability term, dispatching on `se_type` for the regression
  term (model-based under default, cluster-robust sandwich under
  `se_type = "cluster"`) and on `indep_counts` for the
  conservative-vs-asymptotically-exact combination. Only post-treatment
  event times (`e >= 0`) are surfaced in this initial release.
- Added `ggplot2` to `Suggests:` (used by the new `plot.*` methods via
  [`requireNamespace()`](https://rdrr.io/r/base/ns-load.html) guards;
  the package still installs and the estimators still run without
  `ggplot2`).
- Added the slot `cohort_probs_overall` (length-`R` numeric vector of
  marginal cohort probabilities, using the indep-sample variant when
  `indep_counts` was provided, else the in-sample variant) to the S3
  outputs of
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  and the list output of
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md).
  Also added `indep_counts_used` (logical scalar) to the same four
  outputs. The
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  S3 output additionally gains `theta_hat` in `$internal` (the full
  fused-coordinate coefficient vector with intercept). These slots are
  required by the new
  [`eventStudy()`](https://gregfaletto.github.io/fetwfePackage/reference/eventStudy.md)
  machinery and are useful for downstream tooling.

## Version 1.6.1 (2026-05-12)

- Added a no-covariate side-by-side demonstration of
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  to `vignettes/etwfe_betwfe_vignette.Rmd`. The main vignette
  `vignettes/vignette.Rmd` now points readers at that section near the
  divorce-data application. An explicit `covs = c()` end-to-end test of
  the public
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  entry point was added to `tests/testthat/test-fetwfe.R`. The package
  already supported the no-covariate case (the simulator’s `d = 0` path
  is exercised by `tests/testthat/test-genCoefs.R` and
  `tests/testthat/test-simulateData.R`); this release closes the
  showcase gap.

## Version 1.6.0 (2026-05-12)

- Added an experimental `se_type = c("default", "cluster")` argument to
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  and their `*WithSimulatedData()` wrappers. Setting
  `se_type = "cluster"` replaces the package’s Assumption-F1-based
  standard errors with a unit-clustered Liang-Zeger sandwich on the
  bridge-selected support (for FETWFE/BETWFE) or the OLS-selected
  support (for ETWFE/twfeCovs); both `att_se` and `catt_ses` (and the
  derived confidence intervals and p-values) are recomputed from this
  sandwich. For FETWFE/BETWFE, `se_type = "cluster"` is meaningful only
  when `q < 1` (the bridge oracle property is required); for `q >= 1`
  the SE remains `NA` as before. The new option is experimental and the
  underlying theory is pending; see the companion vignette
  `inference_vignette` for the formula, the assumptions it relaxes from
  F1, and the theory-pending caveat. Default is `"default"`, so existing
  callers see no behavior change. The
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods now label
  the SE line “Std. Error (cluster-robust)” / “SE (cluster-robust)” when
  `se_type = "cluster"` was used.

## Version 1.5.6 (2026-05-11)

- The four estimators
  ([`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md))
  and their `*WithSimulatedData()` wrappers now accept a new
  `allow_no_never_treated = TRUE` argument. When the input panel has
  zero never-treated units (previously a hard error), the package
  auto-truncates the panel by dropping time periods at and after the
  latest cohort’s start time — the units in that latest cohort then
  serve as the never-treated comparison group in the retained sub-panel
  — and issues a clear warning naming the dropped periods. Pass
  `allow_no_never_treated = FALSE` to restore the previous hard-error
  behavior. The argument has no effect when the input already contains
  never-treated units.

## Version 1.5.5 (2026-05-11)

- [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md),
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md),
  and
  [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
  now surface a per-cohort `P_value` column in `catt_df` and a top-level
  `att_p_value` field on the returned list. For
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  (which perform bridge regression with selection), the `catt_df` also
  gains a `selected` logical column and the return list gains a
  top-level `att_selected` field; selected-out cohorts have
  `P_value = NA` and `selected = FALSE`. The previously documented but
  non-functional `order_by = "pvalue"` option in the S3
  [`print()`](https://rdrr.io/r/base/print.html) methods now works as
  advertised. See the new “Testing the zero-effect null” section in the
  package vignette for interpretation guidance under FETWFE’s
  restriction selection consistency.

## Version 1.5.4 (2026-05-10)

- Added a new vignette `vignettes/etwfe_betwfe_vignette.Rmd`
  (“Comparison Estimators: ETWFE and BETWFE”) demonstrating
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
  and
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  on simulated panel data (with comparison to true treatment effects via
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)),
  plus practical guidance on when to use each estimator vs. the
  recommended
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).
  Resolves
  [\#17](https://github.com/gregfaletto/fetwfePackage/issues/17).
- Output of
  [`betwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/betwfe.md)
  is now an S3 object of class `betwfe` with
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html), and
  [`coef()`](https://rdrr.io/r/stats/coef.html) methods, matching the
  pattern already in place for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
  and
  [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md).
  Existing field accessors (`$att_hat`, `$att_se`, `$catt_df`, etc.) are
  unchanged.

## Version 1.5.3 (2026-05-10)

- Resolved 11 “Could not resolve link to topic” warnings from
  `devtools::document()` against `R/fetwfe_core.R` and `R/etwfe_core.R`
  by replacing internal-helper Markdown link forms `[func()]` with
  `\code{func()}`, plus one LaTeX-in-`@return` fix to use `\eqn{}`
  instead of `\(...\)`. Internal cleanup; no behavior change. Resolves
  [\#21](https://github.com/gregfaletto/fetwfePackage/issues/21).

## Version 1.5.2 (2026-05-10)

- Fixed two redirected URLs in the main vignette
  (`vignettes/vignette.Rmd`) that pointed at a bookdown.org domain now
  301-redirecting to Posit Connect cloud. Resolves
  [\#20](https://github.com/gregfaletto/fetwfePackage/issues/20).

## Version 1.5.1 (2026-05-10)

- Output of
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  is now an S3 object of class `FETWFE_tes` with
  [`print()`](https://rdrr.io/r/base/print.html) and
  [`summary()`](https://rdrr.io/r/base/summary.html) methods. Existing
  field accessors (`$att_true`, `$actual_cohort_tes`) are unchanged.

## Version 1.5.0 (2025-07-01)

CRAN release: 2025-07-02

- Updates to documentation, various minor tweaks to prepare for CRAN
  submission.

## Version 1.4.1 (2025-06-06)

- Add argument `guarantee_rank_condition` to
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  to provide option to ensure that final design matrix has full column
  rank.

## Version 1.4.0 (2025-06-06)

- Add S3 class for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).

## Version 1.3.2 (2025-06-01)

- Correct some math details, update documentation.

## Version 1.3.1 (2025-06-01)

- Fix some bugs, update documentation.

## Version 1.3.0 (2025-05-25)

- Add functions:
  - [`twfeCovs()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovs.md)
    (implementation of two-way fixed effects with covariates)
  - [`twfeCovsWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/twfeCovsWithSimulatedData.md)
    (analogous to
    [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md))

## Version 1.2.0 (2025-05-24)

- Add functions:
  - `btwfe()` (implementation of bridge-penalized extended two-way fixed
    effects)
  - `btwfeWithSimulatedData()` (analogous to
    [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md))

## Version 1.1.0 (2025-05-23)

- Add functions:
  - [`etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)
    (implementation of extended two-way fixed effects)
  - [`etwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfeWithSimulatedData.md)
    (analogous to
    [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md))
  - [`attgtToFetwfeDf()`](https://gregfaletto.github.io/fetwfePackage/reference/attgtToFetwfeDf.md)
    (converts data.frame formatted for
    [`did::att_gt()`](https://bcallaway11.github.io/did/reference/att_gt.html)
    to format required for
    [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
    and `fewtfe::etwfe()`
  - `ewtfeToFetwfeDf()` (converts data.frame formatted for
    [`etwfe::etwfe()`](https://grantmcdermott.com/etwfe/reference/etwfe.html)
    to format required for
    [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md)
    and
    [`fetwfe::etwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/etwfe.md)

## Version 1.0.0 (2025-05-14)

CRAN release: 2025-05-15

- Update vignettes.

## Version 0.11.2 (2025-05-14)

- Update documentation.

## Version 0.11.1 (2025-05-13)

- Update documentation.

## Version 0.11.0 (2025-05-11)

- Various minor bug fixes and refactoring.

## Version 0.10.4 (2025-05-08)

- Fix issue [\#1](https://github.com/gregfaletto/fetwfePackage/issues/1)
  <https://github.com/gregfaletto/fetwfePackage/issues/1>.

## Version 0.10.3 (2025-05-08)

- Fix bug from previous centering and scaling implementation.

## Version 0.10.2 (2025-05-07)

- Add centering and scaling of covariates before ridge penalty added.

## Version 0.10.1 (2025-03-08)

- Add support for factor covariates in
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md).

## Version 0.10.0 (2025-03-04)

- Add back in functions
  [`genCoefsCore()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefsCore.md)
  and
  [`simulateDataCore()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateDataCore.md)
  for export, and add tests for them. (Though these more flexible
  functions are now available, emphasis for end users will still be on
  using wrapper functions
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md).)

## Version 0.9.0 (2025-03-04)

- Changed implementation of
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  to a wrapper function that creates an object that can be piped into
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md),
  itself a new wrapper function for the function that was previously
  called `genRandomData()`. The output of
  [`simulateData()`](https://gregfaletto.github.io/fetwfePackage/reference/simulateData.md)
  can then be piped into another new wrapper function,
  [`fetwfeWithSimulatedData()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfeWithSimulatedData.md).

## Version 0.8.0 (2025-03-02)

- Added argument `add_ridge` to
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  which adds a ridge regularization term to the (untransformed)
  coefficients in estimation, similarly to the elastic net.

## Version 0.7.0 (2025-03-01)

- Added function
  [`getTes()`](https://gregfaletto.github.io/fetwfePackage/reference/getTes.md)
  to get treatment effects from a vector of coefficients generated by
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md)
  and/or estimated on data generated from `genRandomData()`.

## Version 0.6.0 (2025-02-28)

- Added functions `genRandomData()`, for generating random panel data
  suitable for
  [`fetwfe()`](https://gregfaletto.github.io/fetwfePackage/reference/fetwfe.md),
  and
  [`genCoefs()`](https://gregfaletto.github.io/fetwfePackage/reference/genCoefs.md),
  which generates a random vector of coefficients that is needed as an
  input to `genRandomData()`.

## Version 0.5.1 (2025-02-26)

- Slight updates to handle cases when only one column or row of matrix
  is selected more smoothly.

## Version 0.5.0 (2025-02-25)

- Add support for data with no covariates.

## Version 0.4.5 (2025-02-22)

- Fix typo in definition of `lambda.max_model_size`

## Version 0.4.4 (2025-02-20)

CRAN release: 2025-02-21

- Update DESCRIPTION to align with CRAN requirements.

## Version 0.4.3 (2025-02-19)

- Change URL to DOI in DESCRIPTION.

## Version 0.4.2 (2025-02-16)

- Added more detail to DESCRIPTION.
- Changed how messages are printed to use
  [`message()`](https://rdrr.io/r/base/message.html) instead of
  [`print()`](https://rdrr.io/r/base/print.html), and modified code so
  that all messages are suppressed when the argument `verbose` is FALSE.

## Version 0.4.1 (2025-02-07)

- Modified `.Rbuildignore` to conform with CRAN requirements.

## Version 0.4.0 (2025-02-07)

- Initial release of the `fetwfe` package implementing the Fused
  Extended Two-Way Fixed Effects estimator.
