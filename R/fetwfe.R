#' @import glmnet
#' @importFrom stats rbinom rmultinom rnorm runif sd lm coef pnorm

#' @title Fused extended two-way fixed effects
#'
#' @description Implementation of fused extended two-way fixed effects.
#' Estimates overall ATT as well as CATT (cohort average treatment effects on
#' the treated units).
#'
#' The treatment-effect fusion penalty defaults to a within-/between-cohort
#' geometry (`fusion_structure = "cohort"`) and also supports an event-study
#' geometry (`fusion_structure = "event_study"`, fusing effects at the same
#' time since treatment across cohorts) or a fully custom `fusion_matrix`. See
#' the `fusion_structure` / `fusion_matrix` arguments below and
#' \code{vignette("fusion_structure_vignette", package = "fetwfe")} for guidance
#' on choosing.
#'
#' @param pdata Dataframe; the panel data set. Each row should represent an
#' observation of a unit at a time. Should contain columns as described below.
#' @param time_var Character; the name of a single column containing a variable
#' for the time period. This column is expected to contain integer values (for
#' example, years). Recommended encodings for dates include format YYYY, YYYYMM,
#' or YYYYMMDD, whichever is appropriate for your data. The sorted distinct
#' values are the panel's periods, and event time, the number of periods since
#' a cohort's adoption, counts steps along them whatever the coding: under
#' YYYYMM, 199012 to 199101 is one period.
#' @param unit_var Character; the name of a single column containing a variable
#' for each unit. This column is expected to contain character values (i.e. the
#' "name" of each unit).
#' @param treatment Character; the name of a single column containing a variable
#' for the treatment dummy indicator. This column is expected to contain integer
#' values, and in particular, should equal 0 if the unit was untreated at that
#' time and 1 otherwise. Treatment should be an absorbing state; that is, if
#' unit `i` is treated at time `t`, then it must also be treated at all times
#' `t` + 1, ..., `T`. Any units treated in the first time period will be removed
#' automatically. Under the default `allow_no_never_treated = TRUE`, a panel
#' with no never-treated units is truncated with a warning, provided at least
#' one treated cohort and two periods remain; with
#' `allow_no_never_treated = FALSE` it is an error.
#' @param response Character; the name of a single column containing the
#' response for each unit at each time. The response must be an integer or
#' numeric value.
#' @param covs (Optional.) Either a character vector containing the names of
#' the columns for covariates (e.g., `covs = c("x1", "x2")`), or a one-sided
#' formula (e.g., `covs = ~ x1 + x2`) -- the formula form mirrors the
#' convention used by `did::att_gt(xformla = ...)`. Only additive bare
#' variable names are supported in the formula form; for derived variables,
#' compute them in the data frame first and pass via the character-vector
#' form. All of these columns are expected to contain integer, numeric, or
#' factor values, and any categorical values will be automatically encoded
#' as binary indicators.
#'
#' After units treated in the first period are dropped, each covariate is
#' replaced by each retained unit's value in the first time period (later-period
#' values are ignored). A covariate is dropped with a warning if any retained
#' unit has a missing value in the first period, or if all retained units share
#' the same first-period value. For factor covariates, levels unused among
#' retained units in the first period are dropped, the first remaining level
#' (in `levels()` order) serves as the baseline, and each other remaining
#' level becomes a binary indicator named `factor_level`. For `fetwfe()`,
#' `betwfe()`, and rank-deficient `etwfe(add_ridge = TRUE)` fits, estimates
#' depend on the baseline (set it with [stats::relevel()] for unordered
#' factors, or via `levels` in [factor()]); unpenalized `etwfe()` and
#' `twfeCovs()` fits (`add_ridge = FALSE`) are invariant to baseline choice.
#'
#' If no covariates are provided, the treatment effect
#' estimation will proceed, but it will only be valid under unconditional
#' versions of the parallel trends and no anticipation assumptions. Default
#' is c().
#' @param indep_counts (Optional.) Integer; a vector of cohort counts from a
#' sample independent of `pdata`: the number of units in the untreated cohort,
#' then in each treated cohort in adoption order. When supplied, the cohort
#' probabilities that weight the overall ATT and the [eventStudy()] estimates
#' come from these counts instead of from `pdata`.
#' The counts describe the panel the estimator fits: units
#' treated in the first period are dropped, and on a panel with no
#' never-treated units the latest cohort becomes the untreated cohort (see
#' `allow_no_never_treated`). So the length of `indep_counts` must equal 1 plus
#' the number of treated cohorts that remain, all entries must be strictly
#' positive, and the counts must sum to the number of units that remain. It is
#' not needed for an exact standard error: the default standard error is
#' already asymptotically exact (see `se_type`). Default is NA (cohort
#' probabilities come from `pdata`).
#' @param sig_eps_sq (Optional.) Numeric; the variance of the row-level IID
#' noise assumed to apply to each observation. See Section 2 of Faletto (2025)
#' for details. When `gls` is `TRUE`, it is best to provide this variance and
#' `sig_eps_c_sq` if both are known (for example, if you are using simulated
#' data); if this variance is unknown, this argument can be omitted, and the
#' variance will be estimated by
#' REML on the linear mixed-effects model `y ~ X + (1 | unit)` via
#' `lme4::lmer` (Bates et al. 2015; Patterson & Thompson 1971). When `gls` is
#' `TRUE` and both variances are supplied, `sig_eps_sq` also sets the scale of
#' the bridge penalty's grid (the
#' response is divided by `sqrt(sig_eps_sq)` before the fit), so a
#' value supplied in the wrong units can move the estimates, not only their
#' standard errors. Default is NA.
#' @param sig_eps_c_sq (Optional.) Numeric; the variance of the unit-level IID
#' noise (random effects) assumed to apply to each observation. See Section 2 of
#' Faletto (2025) for details. When `gls` is `TRUE`, it is best to provide this
#' variance and `sig_eps_sq` if both are known (for example, if you are using
#' simulated data); if this variance is unknown, this argument can be omitted,
#' and the variance will be estimated by REML via `lme4::lmer` on the
#' linear mixed-effects model `y ~ X + (1 | unit)` (Bates et al. 2015;
#' Patterson & Thompson 1971). Default is NA.
#' @param lambda.max (Optional.) Numeric. Used only on the BIC route
#' (`lambda_selection = "bic"`), which selects `lambda` by BIC over a grid. The
#' largest `lambda` in the grid will be `lambda.max`. If no `lambda.max` is
#' provided, one will be selected automatically. The model
#' will be sparse, and ideally all of the following are true at once: the
#' smallest model (the one corresponding to `lambda.max`) selects close to 0
#' features, the largest model (the one corresponding to `lambda.min`) selects
#' close to `p` features, `nlambda` is large enough so that models are
#' considered at every feasible model size, and `nlambda` is small enough so
#' that the computation doesn't become infeasible. You may
#' want to manually tweak `lambda.max`, `lambda.min`, and `nlambda` to try
#' to achieve these goals, particularly if the selected model size is very
#' close to the model corresponding to `lambda.max` or `lambda.min`, which could
#' indicate that the range of `lambda` values was too narrow or coarse. You can
#' use the function outputs `lambda.max_model_size`, `lambda.min_model_size`, and
#' `lambda_star_model_size` to try to assess this. Default is NA.
#' @param lambda.min (Optional.) Numeric. Used only on the BIC route: the
#' smallest `lambda` penalty parameter considered. See the description of
#' `lambda.max` for details. Default is NA.
#' @param nlambda (Optional.) Integer. Used only on the BIC route: the total
#' number of `lambda` penalty parameters considered. See the description of
#' `lambda.max` for details. Default is 100.
#' @param q (Optional.) Numeric; determines what `L_q` penalty is used for the
#' fusion regularization. `q` = 1 is the lasso, and for 0 < `q` < 1, it is
#' possible to get standard errors and confidence intervals. Must be in `(0, 1]`
#' (Faletto 2025 defines `q` in `(0, 2]`, but `q > 1` is not currently
#' supported). Default is 0.5.
#' @param verbose Logical; if TRUE, more details on the progress of the function will
#' be printed as the function executes. Default is FALSE.
#' @param alpha Numeric; function will calculate (1 - `alpha`) confidence intervals
#' for the cohort average treatment effects that will be returned in `catt_df`.
#' @param add_ridge (Optional.) Logical; if TRUE, adds a small amount of ridge
#' regularization to the (untransformed) coefficients to stabilize estimation.
#' Default is FALSE.
#' @param allow_no_never_treated (Optional.) Logical; if `TRUE` (default) and
#' the input panel contains no never-treated units, the panel is auto-truncated
#' by dropping time periods at and after the latest cohort's start time --- the
#' units in that latest cohort then serve as the never-treated comparison group
#' in the retained sub-panel --- with a warning naming the dropped periods. If
#' `FALSE`, the estimator stops with an error in this case (the package's
#' behavior prior to version 1.5.6). The argument has no effect when the input
#' already contains never-treated units. Default is `TRUE`.
#' @param se_type Character; one of `"default"`, `"conservative"`, or
#' `"cluster"`. `"default"` returns the tight Gaussian variance
#' `sqrt(att_var_1 + att_var_2)`, which is asymptotically exact when cohort
#' probabilities are estimated by the package's default cohort
#' sample-proportions estimator (`hat_pi_g = N_g / N`) or any other standard
#' outcome-free influence-function propensity-score estimator (multinomial
#' logit, any GLM on `W | X`, kernel/series regression of `1{W = g}` on `X`)
#' (shown in a revision of Faletto (2025) in preparation; see
#' `vignette("inference_vignette")`).
#' `"conservative"` returns the Cauchy-Schwarz upper bound
#' `sqrt(att_var_1 + att_var_2 + 2 * sqrt(att_var_1 * att_var_2))`, which
#' arXiv v4 of Faletto (2025) proves for cohort weights estimated on the same
#' data (Theorems 6.4(c) and C.1(h)); because `"default"` is exact for outcome-free
#' estimators, `"conservative"` is only needed if the propensity-score
#' estimator uses outcome residuals and may correlate with the regression noise
#' (e.g., a Robins-Rotnitzky-augmented doubly-robust estimator, which the
#' package does not currently implement). Supplying `indep_counts` makes `"conservative"`
#' give the same standard error as `"default"` (matching the two-sample regime
#' of Theorem 6.4(b)). `"cluster"` is an
#' *experimental* unit-clustered Liang-Zeger sandwich SE on the
#' bridge-selected support (see the companion vignette
#' `inference_vignette` for the formula, the assumptions, and the
#' theory-pending caveat); only meaningful when `q < 1` (the bridge
#' oracle property is required), and the SE is `NA` regardless of
#' `se_type` whenever `calc_ses` is `FALSE` (see `att_se`). The default
#' value of `"default"` corresponds to the new tight Gaussian default
#' introduced in version 1.12.0; previous versions used the conservative
#' Cauchy-Schwarz formula as the default. To recover the prior
#' conservative default behavior, pass `se_type = "conservative"` without
#' `indep_counts`.
#' @param lambda_selection Character; method for selecting the bridge
#'   penalty parameter `lambda`. Either `"cv"` (10-fold cross-validation
#'   on `cv.grpreg`; the v1.13.0+ default) or `"bic"` (BIC over the
#'   `grpreg` lambda grid; the prior default for v1.12.0 and earlier).
#'   `"cv"` is the default and recommended choice; on the
#'   `bacondecomp::divorce` application, BIC keeps 1 feature where CV
#'   keeps 36. The default switched in v1.13.0 after simulation studies
#'   found severe finite-sample bias under the prior BIC default (#164),
#'   which in moderate dimensions was later traced to an intercept-scaling
#'   bug in BIC scoring (fixed in #590). See the inference vignette
#'   section "Choosing the bridge penalty parameter" for details.
#' @param cv_folds Integer; number of folds for the CV path. Ignored when
#'   `lambda_selection = "bic"`. Default is 10.
#' @param cv_seed Integer or `NULL`; the seed passed to `set.seed()` to draw
#'   the cross-validation folds. The folds are row-level: the draw is assigned
#'   to the rows unit by unit, with the units in an order computed from their
#'   data rather than from their IDs. So relabeling the units does not change
#'   which `lambda` cross-validation selects, except through REML's small
#'   dependence on unit order when the noise variances are estimated (#535). If
#'   supplied, must be within `+/- .Machine$integer.max`.
#'   If `NULL` (the default), the seed defaults internally to
#'   `as.integer(N * T)` so consecutive calls on the same dataset are
#'   reproducible without the user having to specify a seed. The seed
#'   actually used is stored on the returned object as `cv_seed`.
#'   Ignored when `lambda_selection = "bic"`.
#' @param fusion_structure Character; one of `"cohort"` or `"event_study"`.
#'   `"cohort"` (the default) uses the within-cohort / between-cohort two-way
#'   fusion penalty. `"event_study"` instead fuses treatment effects at the same
#'   time since treatment (event time `e = t - g`) across cohorts. The
#'   event-study penalty carries the same theoretical guarantees as the default
#'   (Faletto 2025); the same fusion structure applies to the base
#'   treatment-effect block and, when `d > 0`, to each covariate-by-treatment
#'   interaction block (the fixed-effect blocks are unchanged).
#' @param fusion_matrix (Optional.) Numeric matrix or `NULL` (the default). An
#'   advanced-use override: a user-supplied `num_treats x num_treats` forward
#'   differences matrix `D_N` for the treatment-effect block, encoding an
#'   arbitrary fusion structure beyond the two built-ins. When non-`NULL` it
#'   overrides `fusion_structure` for the base treatment-effect block and, when
#'   `d > 0`, for all `d` covariate-by-treatment interaction blocks (the
#'   fixed-effect blocks are unchanged); the estimator uses `solve(fusion_matrix)`
#'   internally. The rows/columns are interpreted in the cohort-major `(g, t)`
#'   order used internally for the treatment effects: row/column `i`
#'   corresponds to base treatment effect `i`, with the cohorts in adoption
#'   order and each cohort's effects in event-time order. A cohort first
#'   treated at position `k` among the `T` periods has `T - k + 1` effects, and
#'   `num_treats` is their total over the treated cohorts; when the cohorts
#'   adopt in consecutive periods `2, ..., G + 1`, it equals
#'   `T * G - G * (G + 1) / 2`. The periods and cohorts are those of the panel
#'   `fetwfe()` fits (see the `treatment` and `allow_no_never_treated` entries
#'   of [fetwfe()]), and `length(fit$treat_inds)` from a fit on the same data
#'   gives `num_treats`. `fusion_matrix` must be a finite,
#'   invertible numeric matrix of that exact dimension (otherwise `fetwfe()`
#'   stops). Under the paper's fixed-dimension scoping, *any* finite invertible
#'   `D_N` of that dimension inherits the paper's inferential guarantees: the
#'   theory depends on `D_N` only through its invertibility and singular-value
#'   bounds, which a fixed invertible matrix automatically satisfies, and swapping in a
#'   different `D_N` from this class changes only constant factors. A numerically near-singular (ill-conditioned)
#'   `D_N` still yields a valid point estimator but emits a `warning()` that its
#'   inverse may be unreliable. Default is `NULL` (use the built-in
#'   `fusion_structure`).
#' @param gls (Optional.) Logical; default `TRUE`. When `TRUE`, the design is
#'   GLS-whitened using REML-estimated (or supplied) variance components --- the
#'   standard, efficient path. When `FALSE`, `fetwfe()` **skips GLS whitening and
#'   variance-component estimation entirely**, fitting on the un-whitened
#'   (fusion-transformed) design. This is the high-dimensional (`p >= NT`) path:
#'   REML cannot estimate the variance components there (the `p < N(T - 1)` REML
#'   guard would otherwise stop the fit). A `gls = FALSE` fit has
#'   `calc_ses = FALSE` (no within-selection oracle standard errors) and
#'   un-whitened `internal$X_final` / `internal$y_final`. It gives point
#'   estimates; when `p >= NT`, [simultaneousCIs()] with `method = "bootstrap"`
#'   also gives it cluster-robust simultaneous confidence bands, and when
#'   `p < NT` it has no standard errors. `add_ridge = TRUE` is not supported, and
#'   supplied `sig_eps_sq` / `sig_eps_c_sq` are ignored, under `gls = FALSE`.
#'   A `gls = FALSE` fit is not standardized by a noise-variance estimate, so
#'   its estimates depend on the units of the response (#490).
#' @param ci_type Character; one of `"simultaneous"` (default) or
#'   `"pointwise"`. Controls the confidence-interval bounds reported for the
#'   cohort-specific ATTs (in `catt_df`) and the event-study effects (from
#'   [eventStudy()], shown by `print` / `summary` / `plot`, and surfaced by
#'   [broom::tidy()] on the fitted object and on the [eventStudy()] /
#'   [cohortStudy()] outputs). `"simultaneous"` reports parametric simultaneous
#'   (family-wise, uniform) bands computed via [simultaneousCIs()]: each
#'   family's band covers all of its effects jointly with probability
#'   `1 - alpha`, matching the default presentation of
#'   `did::aggte(cband = TRUE)`. `"pointwise"` reports per-effect Wald intervals
#'   (each covers its own effect with probability `1 - alpha`, no joint
#'   guarantee --- the behavior of versions <= 1.15.1). Both the interval
#'   bounds and the per-cohort p-values (`p_value`) follow `ci_type`: under
#'   `"simultaneous"` the `p_value` is the single-step multiplicity-adjusted
#'   p-value matching the band (Bonferroni under `se_type = "conservative"`
#'   without `indep_counts`), under `"pointwise"` the per-cohort Wald p-value
#'   (#200). The standard errors
#'   (`se`) and selection flags (`selected`) are the same under both settings,
#'   and the overall-ATT confidence interval (a single scalar) is unaffected.
#'   When standard errors are unavailable (`calc_ses` is `FALSE`; for example
#'   `q = 1`, `gls = FALSE`, or a rank-deficient design) the bounds are `NA`
#'   under both settings. Default is `"simultaneous"`.
#' @return An object of class \code{fetwfe} containing the following elements:
#' \item{att_hat}{The estimated overall average treatment effect for a randomly selected treated unit.}
#' \item{att_se}{A standard error for the ATT. Under the default `se_type = "default"`, the SE is the tight Gaussian variance `sqrt(att_var_1 + att_var_2)`. This is asymptotically exact when cohort probabilities are estimated by the package's default cohort sample-proportions estimator `hat_pi_g = N_g / N` (or by multinomial logit, any GLM on `W | X`, or kernel/series regression of `1{W = g}` on `X`), because the regression and propensity-score noise terms are asymptotically orthogonal (shown in a revision of Faletto (2025) in preparation; see `vignette("inference_vignette")`). Under `se_type = "conservative"` (or in version <= 1.11.7 by default), the SE is the Cauchy-Schwarz upper bound `sqrt(att_var_1 + att_var_2 + 2 * sqrt(att_var_1 * att_var_2))`, which arXiv v4 of Faletto (2025) proves for cohort weights estimated on the same data (Theorems 6.4(c) and C.1(h)). When `indep_counts` is provided, `"conservative"` gives the same `att_se` as `"default"` (Theorem 6.4(b)), and `"cluster"` still uses the cluster-robust sandwich for `att_var_1`. `NA` when standard errors were not computed (`calc_ses` is `FALSE`), for example when `q = 1` or `gls = FALSE`.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out fallback). See the package vignette section "Testing the zero-effect null" for interpretation guidance under selection consistency.}
#' \item{att_selected}{Logical scalar; `TRUE` if `att_hat` is not exactly zero (i.e., at least one cohort's bridge-penalized coefficient survived selection), `FALSE` otherwise. Under FETWFE Theorem 6.2 (restriction selection consistency), `att_selected = FALSE` is the asymptotic statement that the truth is zero.}
#' \item{catt_hats}{A named vector containing the estimated average treatment effects for each cohort.}
#' \item{catt_ses}{A vector containing the (asymptotically exact, non-conservative) standard errors for the estimated average treatment effects within each cohort, named by cohort when they were computed. `NA` when `calc_ses` is `FALSE`, for example when `q = 1` or `gls = FALSE`.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each cohort conditional on being treated, which was used in calculating `att_hat`. If `indep_counts` was provided, `cohort_probs` was calculated from that; otherwise, it was calculated from the counts of units in each treated cohort in `pdata`.}
#' \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names (`cohort`), average treatment effects (`estimate`), standard errors (`se`), `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), per-cohort p-values (`p_value`), and a `selected` logical flag (`TRUE` when the bridge penalty left the cohort's CATT nonzero). For selected-out cohorts (`selected = FALSE`), `p_value` is `NA` --- the inferential content lives in `selected`. The `catt_df` S3 class makes `[[` / `$` / `[` access on the pre-1.11.0 Title-Case column names (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`) `stop()` with a migration message pointing to the new name. See `NEWS.md` for the rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to the treatment effects for each cohort at each time.}
#' \item{treat_int_inds}{The indices of `beta_hat` corresponding to the interactions between the treatment effects for each cohort at each time and the covariates.}
#' \item{sig_eps_sq}{When `gls` is `TRUE`, the provided `sig_eps_sq` if both variances were provided, and otherwise the REML estimate; `NA` when `gls` is `FALSE`.}
#' \item{sig_eps_c_sq}{When `gls` is `TRUE`, the provided `sig_eps_c_sq` if both variances were provided, and otherwise the REML estimate; `NA` when `gls` is `FALSE`.}
#' \item{lambda.max}{The largest `lambda` of the grid used, which is a supplied `lambda.max` only on the BIC route. (This is returned to help with getting a reasonable range of `lambda` values for grid search.)}
#' \item{lambda.max_model_size}{The number of selected features (excluding the always-present intercept) at `lambda.max` (the smallest model size). As mentioned above, ideally this value is close to 0.}
#' \item{lambda.min}{Either the provided `lambda.min` or the one that was used, if a value wasn't provided.}
#' \item{lambda.min_model_size}{The number of selected features (excluding the always-present intercept) at `lambda.min` (the largest model size). As mentioned above, ideally this value is close to `p`.}
#' \item{lambda_star}{The value of `lambda` chosen by the selection method recorded in `lambda_selection`. If this value is close to `lambda.min` or `lambda.max`, that could suggest that the range of `lambda` values should be expanded.}
#' \item{lambda_star_model_size}{The number of selected features (excluding the always-present intercept) in the chosen model. If this value is close to `lambda.max_model_size` or `lambda.min_model_size`, that could suggest that the range of `lambda` values should be expanded.}
#' \item{lambda_selection}{Character scalar; either `"cv"` (10-fold cross-validation on `cv.grpreg`; v1.13.0+ default) or `"bic"` (BIC over the `grpreg` lambda grid; the prior default). Mirrors the `lambda_selection` argument the user passed.}
#' \item{cv_folds}{Integer scalar; the `cv_folds` value used when `lambda_selection = "cv"`, `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{cv_seed}{Integer scalar; the seed actually fed to `set.seed()` to draw the cross-validation folds. Defaults to `as.integer(N * T)` when the user did not pass a seed. `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{fusion_structure}{Character scalar; the `fusion_structure` argument the user passed (`"cohort"` or `"event_study"`), recording which fusion-penalty differences matrix was used for the treatment effects.}
#' \item{fusion_matrix}{The user-supplied custom forward differences matrix `D_N` (a `num_treats x num_treats` numeric matrix), or `NULL` if none was supplied. When non-`NULL` it overrode `fusion_structure` for the base treatment-effect block and, when `d > 0`, for all `d` covariate-by-treatment interaction blocks (the fixed-effect blocks are unchanged); the estimator used `solve(fusion_matrix)` internally. See the `fusion_matrix` argument.}
#' \item{N}{The final number of units that were in the data set used for estimation (after any units may have been removed because they were treated in the first time period).}
#' \item{T}{The number of time periods in the final data set.}
#' \item{G}{The final number of treated cohorts that appear in the final data set.}
#' \item{R}{Deprecated alias for \code{G}, retained for backward compatibility; populated with the same value. Use \code{G}. Will be removed in a future release.}
#' \item{d}{The final number of covariate columns used in estimation, counting expanded factor indicators (for example, a numeric covariate plus a three-level factor contributes `d = 3`), after dropping any covariate column that has a missing value in the first time period for at least one retained unit or takes the same first-period value for every retained unit.}
#' \item{p}{The final number of columns in the full set of covariates used to estimate the model.}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{calc_ses}{Logical indicating whether standard errors were calculated. Same as `$internal$calc_ses`; duplicated at top level for parity with `etwfe()`, `betwfe()`, and `twfeCovs()` (#180).}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` / `eventStudy()` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
#' \item{y_mean}{Numeric scalar; the mean of the original (pre-centering)
#'   response. Stored so `augment()` can return fitted values on the
#'   original-response scale.}
#' \item{response_col_name}{Character scalar; the name of the response
#'   column in the original `pdata`. Consumed by `augment.<class>()`.}
#' \item{time_var, unit_var, treatment}{Character scalars; the
#'   `time_var` / `unit_var` / `treatment` arguments the user passed.
#'   Consumed by `augment.<class>()` when auto-aligning a user-supplied
#'   panel to the fitted design (e.g., dropping first-period-treated
#'   units the estimator removed internally, and sorting rows to match
#'   the design matrix's internal `(unit, time)` order).}
#' \item{covs}{Character vector; the original `covs` argument the user
#'   passed (before any factor expansion the estimator performed
#'   internally).}
#' \item{internal}{A list containing internal outputs that are typically not needed for interpretation:
#'   \describe{
#'     \item{X_ints}{The design matrix created containing all interactions, time and cohort dummies, etc.}
#'     \item{y}{The vector of responses, containing `nrow(X_ints)` entries.}
#'     \item{X_final}{The design matrix after applying the change in coordinates to fit the model, GLS-whitened when `gls` is `TRUE` (see `gls`).}
#'     \item{y_final}{The final response, GLS-whitened when `gls` is `TRUE` (see `gls`), with `p` zeros appended for the ridge penalty when `add_ridge` is `TRUE`.}
#'     \item{theta_hat}{The vector of estimated coefficients in the transformed (fused) space, including the intercept as the first element.}
#'     \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#'     \item{variance_components}{A list exposing the two variance pieces (`att_var_1`, `att_var_2`) plus their package-notation counterparts (`V_1`, `V_2`), the unit-scaled variance estimators (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`, `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled `hat_v_N = T * tilde_v_N`. The Wald CI is `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]` (equivalently `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto 2025). New in v1.12.0 (issue #141 + #146).}
#'     \item{first_year}{Integer or numeric scalar; the first (earliest) `time_var` value in the panel after `idCohorts()` processing. Consumed by `eventStudy()` to map `cohort_probs`' cohort labels (treatment-start years) to 1-based panel-time-index offsets when the labels are integer-coercible. New in v1.13.3 (issue #174).}
#'     \item{d_inv_treat}{The inverted custom treatment-effect fusion block `solve(fusion_matrix)` (a `num_treats x num_treats` numeric matrix), or `NULL` if no `fusion_matrix` was supplied. Consumed by `eventStudy()` and `simultaneousCIs()` so the access-time bands reuse the same fusion block the fit used (#236).}
#'   }
#' }
#'
#' The object has methods for \code{print()}, \code{summary()}, and \code{coef()}. By default, \code{print()} and \code{summary()} only show the essential outputs. To see internal details, use \code{print(x, show_internal = TRUE)} or \code{summary(x, show_internal = TRUE)}. The \code{coef()} method returns the vector of estimated coefficients (\code{beta_hat}).
#'
#' @author Gregory Faletto
#' @references
#' Faletto, G (2025). Fused Extended Two-Way Fixed Effects for
#' Difference-in-Differences with Staggered Adoptions.
#' \emph{arXiv preprint arXiv:2312.05985}.
#' \url{https://arxiv.org/abs/2312.05985}.
#'
#' Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting
#' Linear Mixed-Effects Models Using lme4. \emph{Journal of Statistical
#' Software}, 67(1), 1-48. \doi{10.18637/jss.v067.i01}.
#'
#' Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. \emph{Biometrika}, 58(3),
#' 545-554.
#'
#' Pinheiro, J. C., & Bates, D. M. (2000). \emph{Mixed-Effects Models in
#' S and S-PLUS}. Springer.
#' @seealso \code{vignette("fusion_structure_vignette", package = "fetwfe")} for
#'   guidance on choosing between the cohort (default) and event-study fusion
#'   penalties and on supplying a custom \code{fusion_matrix}.
#' @examples
#' # `bacondecomp` (which supplies the `divorce` data) is a Suggests-only
#' # dependency, so guard the example on its availability. The fit is wrapped in
#' # \donttest{} because it is slower than a toy example.
#' \donttest{
#' if (requireNamespace("bacondecomp", quietly = TRUE)) {
#'   library(bacondecomp)
#'
#'   data(divorce)
#'
#'   # Stevenson & Wolfers (2006): the effect of unilateral ("no-fault") divorce
#'   # reforms on female suicide rates. Restrict to the female subset
#'   # (`sex == 2`); `changed` is already the absorbing 0/1 reform indicator, and
#'   # the elasticity-scaled female suicide rate is the response.
#'   divorce_f <- divorce[divorce$sex == 2, ]
#'
#'   # Uses the data from the empirical application in Faletto (2025, Sec. 8).
#'   # The 9 states already treated by 1964 are auto-dropped as
#'   # first-period-treated, and `murderrate` is auto-dropped (missing in 1964
#'   # for one state); both are reported as (expected) warnings. The noise
#'   # variances are supplied (precomputed by REML) to keep the example fast and
#'   # reproducible; the default lambda_selection is "cv" (10-fold
#'   # cross-validation).
#'   res <- fetwfe(
#'       pdata = divorce_f,
#'       time_var = "year",
#'       unit_var = "st",
#'       treatment = "changed",
#'       covs = c("murderrate", "lnpersinc", "afdcrolls"),
#'       response = "suiciderate_elast_jag",
#'       sig_eps_sq = 0.0344,
#'       sig_eps_c_sq = 0.1507,
#'       q = 0.5)
#'
#'   # FETWFE estimates a negative overall ATT on the elasticity-scaled female
#'   # suicide rate, with a 95% confidence interval that excludes zero.
#'   # The selection step retains heterogeneous cohort effects (several cohorts
#'   # are pruned to exactly zero), rather than fusing to a single common effect.
#'   print(res, max_cohorts = Inf)
#' }
#' }
#'
#' @export
fetwfe <- function(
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
	ci_type = c("simultaneous", "pointwise"),
	fusion_structure = c("cohort", "event_study"),
	fusion_matrix = NULL,
	gls = TRUE
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
	ci_type <- match.arg(ci_type)
	# #307: `gls = FALSE` skips GLS whitening + variance-component estimation (the
	# high-dimensional `p >= NT` path, where REML cannot estimate Omega). Validate
	# it and its interactions before any heavy work.
	if (!is.logical(gls) || length(gls) != 1L || is.na(gls)) {
		stop(
			"fetwfe(): `gls` must be a single logical (TRUE or FALSE).",
			call. = FALSE
		)
	}
	if (!gls) {
		if (isTRUE(add_ridge)) {
			stop(
				"fetwfe(): `add_ridge = TRUE` is not supported with `gls = FALSE`. ",
				"Re-fit with `add_ridge = FALSE`.",
				call. = FALSE
			)
		}
		if (!is.na(sig_eps_sq) || !is.na(sig_eps_c_sq)) {
			warning(
				"fetwfe(): `sig_eps_sq` / `sig_eps_c_sq` are ignored when ",
				"`gls = FALSE` (no GLS whitening is performed); the fit uses the ",
				"un-whitened design.",
				call. = FALSE
			)
		}
	}
	# Record whether the user explicitly passed `fusion_structure` so we can
	# emit a one-line override notice when a custom `fusion_matrix` is also
	# supplied (the matrix wins for the treatment block; #236).
	fusion_structure_supplied <- !missing(fusion_structure)
	fusion_structure <- match.arg(fusion_structure)
	# #185 A2: `se_type` (validated immediately via match.arg above) and
	# `lambda_selection` (validated downstream) intentionally use different
	# timing -- match.arg gives a precise, abbreviation-aware error at the call
	# site, whereas `lambda_selection` is validated downstream by
	# `checkFetwfeInputs()` as part of the collect-all-violations pattern, so a
	# user passing both a bad `lambda_selection` and a bad `cv_folds` /
	# `cv_seed` sees all the violations at once.

	# Normalize `covs` to a character vector if a one-sided formula was
	# supplied (#28). All downstream code assumes the character-vector
	# form; this is the only place that needs to know about formulas.
	covs <- .process_covs_input(covs)

	# Capture original user-supplied args so they can be stored on the output
	# for `augment()` when it needs to re-prep `data`.
	# `covs` in particular gets reassigned later to its post-factor-expansion
	# form; we want the original on the output.
	covs_orig <- covs

	# Steps 3-5: input validation + auto-truncation + design-matrix prep.
	prep <- .run_estimator_input_prep(
		pdata = pdata,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		response = response,
		covs = covs,
		indep_counts = indep_counts,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		q = q,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		allow_no_never_treated = allow_no_never_treated,
		estimator_type = "fetwfe",
		lambda_selection = lambda_selection,
		cv_folds = cv_folds,
		cv_seed = cv_seed
	)

	pdata <- prep$pdata
	covs <- prep$covs
	X_ints <- prep$X_ints
	y <- prep$y
	y_mean <- prep$y_mean
	N <- prep$N
	T <- prep$T
	d <- prep$d
	p <- prep$p
	in_sample_counts <- prep$in_sample_counts
	num_treats <- prep$num_treats
	first_inds <- prep$first_inds
	first_year <- prep$first_year
	G <- prep$G
	indep_count_data_available <- prep$indep_count_data_available

	rm(prep)

	# T == 2 is the unique no-fusion configuration: it forces G = 1,
	# num_treats = 1, and a degenerate time-FE block, so every fused block is
	# trivial and no fusion penalty applies. The bridge penalty then reduces to
	# individual shrinkage of the (single) treatment effect rather than fusing
	# anything. This is fetwfe-specific (etwfe/twfeCovs are unpenalized; betwfe
	# applies the bridge to the raw coefficients and never fuses), so the warning
	# lives here in fetwfe() rather than in the shared input prep. A late-adopting
	# single cohort with T >= 3 still fuses the time fixed effects, so it does NOT
	# warn (T is known here, after prep).
	if (T == 2) {
		warning(
			"No fusion penalty applies at T = 2 (a single treatment effect and a single time difference leave nothing to fuse); the bridge penalty reduces to individual shrinkage."
		)
	}

	# User-supplied custom fusion matrix (#236). Validated here -- after prep
	# (so `num_treats`, `G`, `T` are known) and before `fetwfe_core()`. When
	# supplied, `d_inv_treat <- solve(fusion_matrix)` overrides
	# `fusion_structure` for the base treatment-effect block and (when `d > 0`)
	# all covariate-by-treatment interaction blocks throughout the fit and
	# is stored on the object for the access-time accessors (eventStudy(),
	# simultaneousCIs()).
	d_inv_treat <- .validate_fusion_matrix(
		fusion_matrix = fusion_matrix,
		num_treats = num_treats,
		G = G,
		T = T,
		fusion_structure_supplied = fusion_structure_supplied,
		verbose = verbose
	)

	res <- fetwfe_core(
		X_ints = X_ints,
		y = y,
		in_sample_counts = in_sample_counts,
		N = N,
		T = T,
		d = d,
		p = p,
		num_treats = num_treats,
		first_inds = first_inds,
		indep_counts = indep_counts,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda,
		q = q,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		se_type = se_type,
		lambda_selection = lambda_selection,
		cv_folds = cv_folds,
		cv_seed = cv_seed,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat,
		gls = gls
	)

	out <- .assemble_bridge_estimator(
		res = res,
		q = q,
		indep_count_data_available = indep_count_data_available,
		lambda_selection = lambda_selection,
		cv_folds = cv_folds,
		alpha = alpha,
		se_type = se_type,
		ci_type = ci_type,
		y_mean = y_mean,
		response = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs_orig = covs_orig,
		first_year = first_year,
		is_fetwfe = TRUE,
		fusion_structure = fusion_structure,
		fusion_matrix = fusion_matrix,
		d_inv_treat = d_inv_treat
	)
	return(out)
}


#' Run FETWFE on Simulated Data
#'
#' @description
#' This function runs the fused extended two-way fixed effects estimator (\code{fetwfe()}) on
#' simulated data. It is simply a wrapper for \code{fetwfe()}: it accepts an object of class
#' \code{"FETWFE_simulated"} (produced by \code{simulateData()}) and unpacks the necessary
#' components to pass to \code{fetwfe()}. So the outputs match \code{fetwfe()}, and the needed inputs
#' match their counterparts in \code{fetwfe()}.
#'
#' @param simulated_obj An object of class \code{"FETWFE_simulated"} containing the simulated panel
#' data and design matrix.
#' @param lambda.max (Optional.) Numeric. Used only on the BIC route
#' (`lambda_selection = "bic"`), which selects `lambda` by BIC over a grid. The
#' largest `lambda` in the grid will be `lambda.max`. If no `lambda.max` is
#' provided, one will be selected automatically. The model
#' will be sparse, and ideally all of the following are true at once: the
#' smallest model (the one corresponding to `lambda.max`) selects close to 0
#' features, the largest model (the one corresponding to `lambda.min`) selects
#' close to `p` features, `nlambda` is large enough so that models are
#' considered at every feasible model size, and `nlambda` is small enough so
#' that the computation doesn't become infeasible. You may
#' want to manually tweak `lambda.max`, `lambda.min`, and `nlambda` to try
#' to achieve these goals, particularly if the selected model size is very
#' close to the model corresponding to `lambda.max` or `lambda.min`, which could
#' indicate that the range of `lambda` values was too narrow. You can use the
#' function outputs `lambda.max_model_size`, `lambda.min_model_size`, and
#' `lambda_star_model_size` to try to assess this. Default is NA.
#' @param lambda.min (Optional.) Numeric. Used only on the BIC route: the
#' smallest `lambda` penalty parameter considered. See the description of
#' `lambda.max` for details. Default is NA.
#' @param nlambda (Optional.) Integer. Used only on the BIC route: the total
#' number of `lambda` penalty parameters considered. See the description of
#' `lambda.max` for details. Default is 100.
#' @param verbose Logical; if TRUE, more details on the progress of the function will
#' be printed as the function executes. Default is FALSE.
#' @param alpha Numeric; function will calculate (1 - `alpha`) confidence intervals
#' for the cohort average treatment effects that will be returned in `catt_df`.
#' @param add_ridge (Optional.) Logical; if TRUE, adds a small amount of ridge
#' regularization to the (untransformed) coefficients to stabilize estimation.
#' Default is FALSE.
#' @param allow_no_never_treated (Optional.) Logical; if `TRUE` (default) and
#' the input panel contains no never-treated units, the panel is auto-truncated
#' by dropping time periods at and after the latest cohort's start time --- the
#' units in that latest cohort then serve as the never-treated comparison group
#' in the retained sub-panel --- with a warning naming the dropped periods. If
#' `FALSE`, the estimator stops with an error in this case (the package's
#' behavior prior to version 1.5.6). The argument has no effect when the input
#' already contains never-treated units. Default is `TRUE`.
#' @param se_type Character; one of `"default"`, `"conservative"`, or
#' `"cluster"`, as in [fetwfe()]; see its `se_type` entry. This wrapper passes
#' the simulator's independent cohort counts (`simulated_obj$indep_counts`) to
#' `fetwfe()`, so `"conservative"` gives the same `att_se` as `"default"`.
#' @param cv_folds Integer; number of folds for the CV path. Ignored when
#'   `lambda_selection = "bic"`. Default is 10.
#' @inheritParams fetwfe
#' @param fusion_structure Character; one of `"cohort"` or `"event_study"`.
#'   `"cohort"` (the default) uses the within-cohort / between-cohort two-way
#'   fusion penalty. `"event_study"` instead fuses treatment effects at the same
#'   time since treatment (event time `e = t - g`) across cohorts. The
#'   event-study penalty carries the same theoretical guarantees as the default
#'   (Faletto 2025); the same fusion structure applies to the base
#'   treatment-effect block and, when `d > 0`, to each covariate-by-treatment
#'   interaction block (the fixed-effect blocks are unchanged).
#' @param fusion_matrix (Optional.) Numeric matrix or `NULL` (the default). An
#'   advanced-use override: a user-supplied `num_treats x num_treats` forward
#'   differences matrix `D_N` for the treatment-effect block, encoding an
#'   arbitrary fusion structure beyond the two built-ins. When non-`NULL` it
#'   overrides `fusion_structure` for the base treatment-effect block and, when
#'   `d > 0`, for all `d` covariate-by-treatment interaction blocks (the
#'   fixed-effect blocks are unchanged); the estimator uses `solve(fusion_matrix)`
#'   internally. The rows/columns are interpreted in the cohort-major `(g, t)`
#'   order used internally for the treatment effects: row/column `i`
#'   corresponds to base treatment effect `i`, with the cohorts in adoption
#'   order and each cohort's effects in event-time order. A cohort first
#'   treated at position `k` among the `T` periods has `T - k + 1` effects, and
#'   `num_treats` is their total over the treated cohorts; when the cohorts
#'   adopt in consecutive periods `2, ..., G + 1`, it equals
#'   `T * G - G * (G + 1) / 2`. The periods and cohorts are those of the panel
#'   `fetwfe()` fits (see the `treatment` and `allow_no_never_treated` entries
#'   of [fetwfe()]), and `length(fit$treat_inds)` from a fit on the same data
#'   gives `num_treats`. `fusion_matrix` must be a finite,
#'   invertible numeric matrix of that exact dimension (otherwise `fetwfe()`
#'   stops). Under the paper's fixed-dimension scoping, *any* finite invertible
#'   `D_N` of that dimension inherits the paper's inferential guarantees: the
#'   theory depends on `D_N` only through its invertibility and singular-value
#'   bounds, which a fixed invertible matrix automatically satisfies, and swapping in a
#'   different `D_N` from this class changes only constant factors. A numerically near-singular (ill-conditioned)
#'   `D_N` still yields a valid point estimator but emits a `warning()` that its
#'   inverse may be unreliable. Default is `NULL` (use the built-in
#'   `fusion_structure`).
#' @param gls (Optional.) Logical; default `TRUE`. When `TRUE`, the design is
#'   GLS-whitened using REML-estimated (or supplied) variance components --- the
#'   standard, efficient path. When `FALSE`, `fetwfe()` **skips GLS whitening and
#'   variance-component estimation entirely**, fitting on the un-whitened
#'   (fusion-transformed) design. This is the high-dimensional (`p >= NT`) path:
#'   REML cannot estimate the variance components there (the `p < N(T - 1)` REML
#'   guard would otherwise stop the fit). A `gls = FALSE` fit has
#'   `calc_ses = FALSE` (no within-selection oracle standard errors) and
#'   un-whitened `internal$X_final` / `internal$y_final`. It gives point
#'   estimates; when `p >= NT`, [simultaneousCIs()] with `method = "bootstrap"`
#'   also gives it cluster-robust simultaneous confidence bands, and when
#'   `p < NT` it has no standard errors. `add_ridge = TRUE` is not supported, and
#'   supplied `sig_eps_sq` / `sig_eps_c_sq` are ignored, under `gls = FALSE`.
#'   A `gls = FALSE` fit is not standardized by a noise-variance estimate, so
#'   its estimates depend on the units of the response (#490).
#' @param ci_type Character; one of `"simultaneous"` (default) or
#'   `"pointwise"`. Controls the confidence-interval bounds reported for the
#'   cohort-specific ATTs (in `catt_df`) and the event-study effects (from
#'   [eventStudy()], shown by `print` / `summary` / `plot`, and surfaced by
#'   [broom::tidy()] on the fitted object and on the [eventStudy()] /
#'   [cohortStudy()] outputs). `"simultaneous"` reports parametric simultaneous
#'   (family-wise, uniform) bands computed via [simultaneousCIs()]: each
#'   family's band covers all of its effects jointly with probability
#'   `1 - alpha`, matching the default presentation of
#'   `did::aggte(cband = TRUE)`. `"pointwise"` reports per-effect Wald intervals
#'   (each covers its own effect with probability `1 - alpha`, no joint
#'   guarantee --- the behavior of versions <= 1.15.1). Both the interval
#'   bounds and the per-cohort p-values (`p_value`) follow `ci_type`: under
#'   `"simultaneous"` the `p_value` is the single-step multiplicity-adjusted
#'   p-value matching the band (this wrapper passes `indep_counts`, so
#'   `"conservative"` gives the same p-values as `"default"`), under
#'   `"pointwise"` the per-cohort Wald p-value (#200). The standard errors
#'   (`se`) and selection flags (`selected`) are the same under both settings,
#'   and the overall-ATT confidence interval (a single scalar) is unaffected.
#'   When standard errors are unavailable (`calc_ses` is `FALSE`; for example
#'   `q = 1`, `gls = FALSE`, or a rank-deficient design) the bounds are `NA`
#'   under both settings. Default is `"simultaneous"`.
#' @return An object of class \code{fetwfe} containing the following elements:
#' \item{att_hat}{The estimated overall average treatment effect for a randomly selected treated unit.}
#' \item{att_se}{A standard error for the ATT (see `se_type`). `NA` when standard errors were not computed (`calc_ses` is `FALSE`), for example when `q = 1` or `gls = FALSE`.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out fallback). See the package vignette section "Testing the zero-effect null" for interpretation guidance under selection consistency.}
#' \item{att_selected}{Logical scalar; `TRUE` if `att_hat` is not exactly zero (i.e., at least one cohort's bridge-penalized coefficient survived selection), `FALSE` otherwise. Under FETWFE Theorem 6.2 (restriction selection consistency), `att_selected = FALSE` is the asymptotic statement that the truth is zero.}
#' \item{catt_hats}{A named vector containing the estimated average treatment effects for each cohort.}
#' \item{catt_ses}{A vector containing the (asymptotically exact, non-conservative) standard errors for the estimated average treatment effects within each cohort, named by cohort when they were computed. `NA` when `calc_ses` is `FALSE`, for example when `q = 1` or `gls = FALSE`.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each cohort conditional on being treated, which was used in calculating `att_hat`. If `indep_counts` was provided, `cohort_probs` was calculated from that; otherwise, it was calculated from the counts of units in each treated cohort in `pdata`.}
#' \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names (`cohort`), average treatment effects (`estimate`), standard errors (`se`), `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), per-cohort p-values (`p_value`), and a `selected` logical flag (`TRUE` when the bridge penalty left the cohort's CATT nonzero). For selected-out cohorts (`selected = FALSE`), `p_value` is `NA` --- the inferential content lives in `selected`. The `catt_df` S3 class makes `[[` / `$` / `[` access on the pre-1.11.0 Title-Case column names (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`) `stop()` with a migration message pointing to the new name. See `NEWS.md` for the rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to the treatment effects for each cohort at each time.}
#' \item{treat_int_inds}{The indices of `beta_hat` corresponding to the interactions between the treatment effects for each cohort at each time and the covariates.}
#' \item{sig_eps_sq}{When `gls` is `TRUE`, the provided `sig_eps_sq` if both variances were provided, and otherwise the REML estimate; `NA` when `gls` is `FALSE`.}
#' \item{sig_eps_c_sq}{When `gls` is `TRUE`, the provided `sig_eps_c_sq` if both variances were provided, and otherwise the REML estimate; `NA` when `gls` is `FALSE`.}
#' \item{lambda.max}{The largest `lambda` of the grid used, which is a supplied `lambda.max` only on the BIC route. (This is returned to help with getting a reasonable range of `lambda` values for grid search.)}
#' \item{lambda.max_model_size}{The number of selected features (excluding the always-present intercept) at `lambda.max` (the smallest model size). As mentioned above, ideally this value is close to 0.}
#' \item{lambda.min}{Either the provided `lambda.min` or the one that was used, if a value wasn't provided.}
#' \item{lambda.min_model_size}{The number of selected features (excluding the always-present intercept) at `lambda.min` (the largest model size). As mentioned above, ideally this value is close to `p`.}
#' \item{lambda_star}{The value of `lambda` chosen by the selection method recorded in `lambda_selection`. If this value is close to `lambda.min` or `lambda.max`, that could suggest that the range of `lambda` values should be expanded.}
#' \item{lambda_star_model_size}{The number of selected features (excluding the always-present intercept) in the chosen model. If this value is close to `lambda.max_model_size` or `lambda.min_model_size`, that could suggest that the range of `lambda` values should be expanded.}
#' \item{lambda_selection}{Character scalar; either `"cv"` (10-fold cross-validation on `cv.grpreg`; v1.13.0+ default) or `"bic"` (BIC over the `grpreg` lambda grid; the prior default). Mirrors the `lambda_selection` argument the user passed.}
#' \item{cv_folds}{Integer scalar; the `cv_folds` value used when `lambda_selection = "cv"`, `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{cv_seed}{Integer scalar; the seed actually fed to `set.seed()` to draw the cross-validation folds. Defaults to `as.integer(N * T)` when the user did not pass a seed. `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{fusion_structure}{Character scalar; the `fusion_structure` argument the user passed (`"cohort"` or `"event_study"`), recording which fusion-penalty differences matrix was used for the treatment effects.}
#' \item{fusion_matrix}{The user-supplied custom forward differences matrix `D_N` (a `num_treats x num_treats` numeric matrix), or `NULL` if none was supplied. When non-`NULL` it overrode `fusion_structure` for the base treatment-effect block and, when `d > 0`, for all `d` covariate-by-treatment interaction blocks (the fixed-effect blocks are unchanged); the estimator used `solve(fusion_matrix)` internally. See the `fusion_matrix` argument.}
#' \item{N}{The final number of units that were in the data set used for estimation (after any units may have been removed because they were treated in the first time period).}
#' \item{T}{The number of time periods in the final data set.}
#' \item{G}{The final number of treated cohorts that appear in the final data set.}
#' \item{R}{Deprecated alias for \code{G}, retained for backward compatibility; populated with the same value. Use \code{G}. Will be removed in a future release.}
#' \item{d}{The final number of covariate columns used in estimation, counting expanded factor indicators (for example, a numeric covariate plus a three-level factor contributes `d = 3`), after dropping any covariate column that has a missing value in the first time period for at least one retained unit or takes the same first-period value for every retained unit.}
#' \item{p}{The final number of columns in the full set of covariates used to estimate the model.}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{calc_ses}{Logical indicating whether standard errors were calculated. Same as `$internal$calc_ses`; duplicated at top level for parity with `etwfe()`, `betwfe()`, and `twfeCovs()` (#180).}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` / `eventStudy()` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
#' \item{y_mean}{Numeric scalar; the mean of the original (pre-centering)
#'   response. Stored so `augment()` can return fitted values on the
#'   original-response scale.}
#' \item{response_col_name}{Character scalar; the name of the response
#'   column in the original `pdata`. Consumed by `augment.<class>()`.}
#' \item{time_var, unit_var, treatment}{Character scalars; the
#'   `time_var` / `unit_var` / `treatment` arguments the user passed.
#'   Consumed by `augment.<class>()` when auto-aligning a user-supplied
#'   panel to the fitted design (e.g., dropping first-period-treated
#'   units the estimator removed internally, and sorting rows to match
#'   the design matrix's internal `(unit, time)` order).}
#' \item{covs}{Character vector; the original `covs` argument the user
#'   passed (before any factor expansion the estimator performed
#'   internally).}
#' \item{internal}{A list containing internal outputs that are typically not needed for interpretation:
#'   \describe{
#'     \item{X_ints}{The design matrix created containing all interactions, time and cohort dummies, etc.}
#'     \item{y}{The vector of responses, containing `nrow(X_ints)` entries.}
#'     \item{X_final}{The design matrix after applying the change in coordinates to fit the model, GLS-whitened when `gls` is `TRUE` (see `gls`).}
#'     \item{y_final}{The final response, GLS-whitened when `gls` is `TRUE` (see `gls`), with `p` zeros appended for the ridge penalty when `add_ridge` is `TRUE`.}
#'     \item{theta_hat}{The vector of estimated coefficients in the transformed (fused) space, including the intercept as the first element.}
#'     \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#'     \item{variance_components}{A list exposing the two variance pieces (`att_var_1`, `att_var_2`) plus their package-notation counterparts (`V_1`, `V_2`), the unit-scaled variance estimators (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`, `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled `hat_v_N = T * tilde_v_N`. The Wald CI is `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]` (equivalently `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto 2025). New in v1.12.0 (issue #141 + #146).}
#'     \item{first_year}{Integer or numeric scalar; the first (earliest) `time_var` value in the panel after `idCohorts()` processing. Consumed by `eventStudy()` to map `cohort_probs`' cohort labels (treatment-start years) to 1-based panel-time-index offsets when the labels are integer-coercible. New in v1.13.3 (issue #174).}
#'     \item{d_inv_treat}{The inverted custom treatment-effect fusion block `solve(fusion_matrix)` (a `num_treats x num_treats` numeric matrix), or `NULL` if no `fusion_matrix` was supplied. Consumed by `eventStudy()` and `simultaneousCIs()` so the access-time bands reuse the same fusion block the fit used (#236).}
#'   }
#' }
#'
#' The object has methods for \code{print()}, \code{summary()}, and \code{coef()}. By default, \code{print()} and \code{summary()} only show the essential outputs. To see internal details, use \code{print(x, show_internal = TRUE)} or \code{summary(x, show_internal = TRUE)}. The \code{coef()} method returns the vector of estimated coefficients (\code{beta_hat}).
#'
#' @examples
#' \dontrun{
#'   # Generate coefficients
#'   coefs <- genCoefs(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2, seed = 123)
#'
#'   # Simulate data using the coefficients
#'   sim_data <- simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)
#'
#'   result <- fetwfeWithSimulatedData(sim_data)
#' }
#'
#' @export
fetwfeWithSimulatedData <- function(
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
) {
	# `se_type`, `ci_type` and `fusion_structure` are deliberately forwarded
	# without `match.arg()`: `fetwfe()` runs the same calls on them, so
	# repeating them here would validate each argument twice. Partial matches
	# ("conserv", "point", "event") and the untouched length-2 defaults both
	# resolve identically downstream, because the callee's formal defaults are
	# byte-identical to this wrapper's. Do not restore them (#440).
	# `lambda_selection` is likewise validated downstream by
	# `checkFetwfeInputs()` (collect-all-violations pattern).

	sim <- .unpack_simulated_obj(simulated_obj)

	res <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		indep_counts = sim$indep_counts,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda,
		q = q,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		allow_no_never_treated = allow_no_never_treated,
		se_type = se_type,
		lambda_selection = lambda_selection,
		cv_folds = cv_folds,
		cv_seed = cv_seed,
		ci_type = ci_type,
		fusion_structure = fusion_structure,
		fusion_matrix = fusion_matrix,
		gls = gls
	)

	return(res)
}
