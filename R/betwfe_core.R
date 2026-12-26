#' @title Bridge-penalized extended two-way fixed effects
#'
#' @description Implementation of extended two-way fixed effects with a bridge
#' penalty. Estimates overall ATT as well as CATT (cohort average treatment
#' effects on the treated units).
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
#' @inheritParams fetwfe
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
#' for details. It is best to provide this variance and `sig_eps_c_sq` if both
#' are known (for example, if you are using simulated data); if this variance
#' is unknown, this argument can be omitted, and the variance will be estimated
#' by REML on the linear mixed-effects model `y ~ X + (1 | unit)` via
#' `lme4::lmer` (Bates et al. 2015; Patterson & Thompson 1971). When both
#' variances are supplied, `sig_eps_sq` also sets the scale of the bridge
#' penalty's grid (the response is divided by `sqrt(sig_eps_sq)` before the
#' fit), so a value supplied in the wrong units can move the
#' estimates, not only their standard errors. Default is NA.
#' @param sig_eps_c_sq (Optional.) Numeric; the variance of the unit-level IID
#' noise (random effects) assumed to apply to each observation. See Section 2 of
#' Faletto (2025) for details. It is best to provide this variance and
#' `sig_eps_sq` if both are known (for example, if you are using simulated
#' data); if this variance is unknown, this argument can be omitted, and the
#' variance will be estimated by REML via `lme4::lmer` on the
#' linear mixed-effects model `y ~ X + (1 | unit)` (Bates et al. 2015;
#' Patterson & Thompson 1971). Default is NA.
#' @param lambda.max (Optional.) Numeric. Used only on the BIC route
#' (`lambda_selection = "bic"`), which selects `lambda` by BIC over a grid. The
#' largest `lambda` in the grid will be `lambda.max`. If no `lambda.max` is
#' provided, one will be selected automatically. The model
#' will be sparse, and ideally all of the following are true at once: the model
#' at `lambda.max` selects close to 0 features, the model at `lambda.min`
#' selects close to `p` features, `nlambda` is large enough so that models are
#' considered at every feasible model size, and `nlambda` is small enough so
#' that the computation doesn't become infeasible. You may
#' want to manually tweak `lambda.max`, `lambda.min`, and `nlambda` to try
#' to achieve these goals, particularly if the selected model size is very
#' close to the model corresponding to `lambda.max` or `lambda.min`, which could
#' indicate that the range of `lambda` values was too narrow or coarse. You can
#' use the function outputs `lambda.max_model_size`, `lambda.min_model_size`, and
#' `lambda_star_model_size` to try to assess this. Default is NA.
#' @param lambda.min (Optional.) Numeric. Used only on the BIC route: the
#' smallest `lambda` penalty parameter considered (when `q = 1`, interpreted as
#' the ratio `lambda.min / lambda.max` in `[0, 1)` passed to `glmnet`). See the
#' description of `lambda.max` for details. Default is NA.
#' @param nlambda (Optional.) Integer. Used only on the BIC route: the total
#' number of `lambda` penalty parameters considered. See the description of
#' `lambda.max` for details. Default is 100.
#' @param q (Optional.) Numeric; determines what `L_q` penalty is used for the
#' regularization. `q` = 1 is the lasso, and for 0 < `q` < 1, it is
#' possible to get standard errors and confidence intervals. Must be in `(0, 1]`
#' (`q > 1` is not currently supported). Default is 0.5.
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
#' `sqrt(att_var_1 + att_var_2)` with the paper's differences matrix `D_N`
#' the identity on every coefficient block, since `betwfe()` applies the bridge
#' penalty to the coefficients themselves. This is asymptotically exact for the
#' package's default cohort sample-proportions estimator and for every standard
#' outcome-free influence-function propensity-score estimator (multinomial
#' logit, any GLM on `W | X`, kernel/series regression of `1{W = g}` on `X`)
#' (shown in a revision of Faletto (2025) in preparation; see
#' `vignette("inference_vignette")`).
#' `"conservative"` returns the Cauchy-Schwarz upper bound, which arXiv v4 of
#' Faletto (2025) proves for cohort weights estimated on the same data
#' (Theorems 6.4(c) and C.1(h)); because `"default"` is exact for outcome-free estimators,
#' `"conservative"` is only needed if the propensity-score estimator uses
#' outcome residuals. Supplying `indep_counts` makes `"conservative"` give the same
#' standard error as `"default"` (Theorem 6.4(b)).
#' `"cluster"` is an *experimental* unit-clustered Liang-Zeger sandwich
#' SE on the bridge-selected support (see the companion vignette
#' `inference_vignette` for details). `"cluster"` is only meaningful
#' when `q < 1` (the bridge oracle property is required), and the SE is
#' `NA` regardless of `se_type` whenever `calc_ses` is `FALSE` (see
#' `att_se`). The default `"default"`
#' was the conservative Cauchy-Schwarz formula in versions <= 1.11.7;
#' v1.12.0 switched the default to the tight Gaussian variance.
#' Default is `"default"`.
#' @param lambda_selection Character; method for selecting the
#'   penalty parameter `lambda`. Either `"cv"` (10-fold cross-validation via
#'   `grpreg::cv.grpreg` for `0 < q < 1`, or `glmnet::cv.glmnet` for the
#'   `q = 1` lasso; the v1.13.0+ default) or `"bic"` (BIC over the solver's
#'   lambda grid; the prior default for v1.12.0 and earlier).
#'   `"cv"` is the default and recommended choice (on `betwfe()`, CV
#'   achieves higher CI coverage than BIC in moderate dimensions,
#'   and on `bacondecomp::divorce` BIC keeps 7 features where CV keeps 16).
#'   The default switched in v1.13.0 after severe bias under the prior BIC
#'   default (#164), traced in moderate dimensions to a BIC scoring bug
#'   (#590). See `inference_vignette` ("Choosing the bridge penalty
#'   parameter") for details.
#' @param cv_folds Integer; number of folds for the CV path. Ignored when
#'   `lambda_selection = "bic"`. Default is 10.
#' @param cv_seed Integer or `NULL`; the seed passed to `set.seed()` to draw
#'   the cross-validation folds. The folds are row-level: the draw is assigned
#'   to the rows unit by unit, with the units in an order computed from their
#'   data rather than from their IDs. So relabeling the units does not change
#'   which `lambda` cross-validation selects, except through REML's small
#'   dependence on unit order when the noise variances are estimated (#535). If
#'   supplied, must be within `+/- .Machine$integer.max`. If `NULL` (the default),
#'   the seed defaults internally to `as.integer(N * T)`. Ignored when
#'   `lambda_selection = "bic"`.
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
#'   When standard errors are unavailable (`q = 1`, or a rank-deficient design)
#'   the bounds are `NA` under both settings. Default is `"simultaneous"`.
#' @return An object of class \code{betwfe} containing the following elements:
#' \item{att_hat}{The
#' estimated overall average treatment effect for a randomly selected treated
#' unit.} \item{att_se}{A standard error for the ATT (see `se_type`). `NA` when
#' standard errors were not computed (`calc_ses` is `FALSE`), for example when
#' `q = 1`.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the
#' null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
#' `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out
#' fallback).}
#' \item{att_selected}{Logical scalar; `TRUE` if `att_hat` is not exactly zero,
#' `FALSE` otherwise. BETWFE uses bridge regression directly on the
#' coefficients (rather than on the fused restrictions used by FETWFE); under
#' the bridge oracle property of Kock (2013), `att_selected = FALSE` is an
#' analogous asymptotic statement that the truth is zero under a sparsity
#' assumption different from the one Theorem 6.2 establishes for FETWFE.}
#' \item{catt_hats}{A named vector containing the estimated average treatment
#' effects for each cohort.} \item{catt_ses}{A vector containing the
#' (asymptotically exact, non-conservative) standard errors for the estimated
#' average treatment effects within each cohort, named by cohort. `NA` when
#' `calc_ses` is `FALSE`, for example when `q = 1`.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each
#' cohort conditional on being treated, which was used in calculating `att_hat`.
#' If `indep_counts` was provided, `cohort_probs` was calculated from that;
#' otherwise, it was calculated from the counts of units in each treated
#' cohort in `pdata`.} \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names
#' (`cohort`), average treatment effects (`estimate`), standard errors (`se`),
#' `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), per-cohort
#' p-values (`p_value`), and a `selected` logical flag (`TRUE` when the
#' bridge penalty left the cohort's CATT nonzero). For selected-out cohorts
#' (`selected = FALSE`), `p_value` is `NA`. The `catt_df` S3 class makes
#' `[[` / `$` / `[` access on the pre-1.11.0 Title-Case column names
#' (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`)
#' `stop()` with a migration message pointing to the new name. See
#' `NEWS.md` for the rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to
#' the treatment effects for each cohort at each time.}
#' \item{treat_int_inds}{The indices of `beta_hat` corresponding to the
#' interactions between the treatment effects for each cohort at each time and
#' the covariates.} \item{sig_eps_sq}{The provided `sig_eps_sq` if both
#' variances were provided, and otherwise the REML estimate.}
#' \item{sig_eps_c_sq}{The provided `sig_eps_c_sq` if both variances were
#' provided, and otherwise the REML estimate.}
#' \item{lambda.max}{The largest `lambda` of the grid used, which
#' is a supplied `lambda.max` only on the BIC route. (This is returned to help
#' with getting a reasonable range of `lambda` values for grid search.)}
#' \item{lambda.max_model_size}{The number of selected features (excluding the
#' always-present intercept) at `lambda.max`.
#' As mentioned above, ideally this value is close to 0.}
#' \item{lambda.min}{The smallest `lambda` of the grid used (in response units),
#' which reflects a supplied `lambda.min` only on the BIC route (for `q = 1`,
#' scaled by `lambda.max`).} \item{lambda.min_model_size}{The
#' number of selected features (excluding the always-present intercept) at
#' `lambda.min`. As mentioned above, ideally this value is close to `p` (under
#' `q = 1`, exact lasso paths allow coefficient dropout and re-entry, so
#' intermediate penalties can select more features than `lambda.min`).}\item{lambda_star}{The value of `lambda` chosen
#' by the method recorded in `lambda_selection`. If this value is close to
#' `lambda.min` or `lambda.max`, that could suggest that the range of
#' `lambda` values should be expanded.}
#' \item{lambda_star_model_size}{The number of selected features (excluding the
#' always-present intercept) in the chosen model. If this value is close to
#' `lambda.max_model_size` or `lambda.min_model_size`, that could suggest that
#' the range of `lambda` values should be expanded.}
#' \item{lambda_selection}{Character scalar; either `"cv"` or `"bic"`.
#' Mirrors the `lambda_selection` argument the user passed.}
#' \item{cv_folds}{Integer scalar; the `cv_folds` value used when
#' `lambda_selection = "cv"`, `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{cv_seed}{Integer scalar; the seed actually fed to `set.seed()`
#' to draw the cross-validation folds. Defaults to
#' `as.integer(N * T)` when the user did not pass a seed. `NA_integer_`
#' when `lambda_selection = "bic"`.}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` / `eventStudy()` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
#' \item{X_ints}{The design matrix created containing all
#' interactions, time and cohort dummies, etc.} \item{y}{The vector of
#' responses, containing `nrow(X_ints)` entries.}
#' \item{X_final}{The GLS-whitened design matrix `X_ints`.}
#' \item{y_final}{The GLS-whitened response `y`, with `p` zeros appended for
#' the ridge penalty when `add_ridge` is `TRUE`.}
#' \item{N}{The final number of units that
#' were in the  data set used for estimation (after any units may have been
#' removed because they were treated in the first time period).} \item{T}{The
#' number of time periods in the final data set.} \item{G}{The final number of
#' treated cohorts that appear in the final data set.} \item{R}{Deprecated alias
#' for \code{G}, retained for backward compatibility; populated with the same
#' value. Use \code{G}. Will be removed in a future release.} \item{d}{The final
#' number of covariate columns used in estimation, counting expanded factor
#' indicators (for example, a numeric covariate plus a three-level factor
#' contributes `d = 3`), after dropping any covariate column that has a missing
#' value in the first time period for at least one retained unit or takes the
#' same first-period value for every retained unit.} \item{p}{The final number of columns in the full
#' set of covariates used to estimate the model.}
#' \item{y_mean}{Numeric scalar; mean of the original (pre-centering) response.
#' Stored so `augment()` can return fitted values on the original-response
#' scale.}
#' \item{response_col_name}{Character scalar; the response column name in
#' the original `pdata`. Consumed by `augment.betwfe()`.}
#' \item{time_var, unit_var, treatment}{Character scalars; the corresponding
#' arguments the user passed. Consumed by `augment.betwfe()` when auto-aligning
#' a user-supplied panel to the fitted design.}
#' \item{covs}{Character vector; the original `covs` argument (before factor
#' expansion).}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{internal}{A list containing internal outputs that are typically
#'   not needed for interpretation, packaged here for parity with
#'   `fetwfe()` so downstream consumers can use a single canonical
#'   access path across all four estimator classes (#144). The first
#'   five sub-slots (`X_ints`, `y`, `X_final`, `y_final`, `calc_ses`)
#'   are also duplicated at top level for backward compat;
#'   `variance_components` and `first_year` live only under
#'   `$internal`:
#'   \describe{
#'     \item{X_ints}{The design matrix containing all interactions,
#'       time and cohort dummies, etc. Same value as top-level `X_ints`.}
#'     \item{y}{The vector of responses. Same as top-level `y`.}
#'     \item{X_final}{Same as top-level `X_final`.}
#'     \item{y_final}{The transformed response vector. Same as top-level
#'       `y_final`.}
#'     \item{calc_ses}{Logical indicating whether standard errors were
#'       calculated. Same as top-level `calc_ses`.}
#'     \item{variance_components}{A list exposing the two variance pieces
#'       (`att_var_1`, `att_var_2`) plus package-notation counterparts
#'       (`V_1`, `V_2`), the unit-scaled variance estimators
#'       (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`,
#'       `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled
#'       `hat_v_N = T * tilde_v_N`. The Wald CI is
#'       `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]` (equivalently
#'       `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto 2025). New in
#'       v1.12.0 (issue #141 + #146).}
#'     \item{first_year}{Integer or numeric scalar; the first (earliest)
#'       `time_var` value in the panel after `idCohorts()` processing.
#'       Consumed by `eventStudy()` to map `cohort_probs`' cohort labels
#'       (treatment-start years) to 1-based panel-time-index offsets when
#'       the labels are integer-coercible. New in v1.13.3 (issue #174).}
#'   }
#' }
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
#' Kock, A. B. (2013). Oracle Efficient Variable Selection in Random and
#' Fixed Effects Panel Data Models. \emph{Econometric Theory}, 29(1),
#' 115-152.
#'
#' Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. \emph{Biometrika}, 58(3),
#' 545-554.
#'
#' Pinheiro, J. C., & Bates, D. M. (2000). \emph{Mixed-Effects Models in
#' S and S-PLUS}. Springer.
#' @examples
#' # `bacondecomp` (which supplies the `castle` data) and `lme4` (which the
#' # default fit uses to estimate the variance components) are Suggests-only
#' # dependencies, so guard the example on both.
#' if (requireNamespace("bacondecomp", quietly = TRUE) &&
#'     requireNamespace("lme4", quietly = TRUE)) {
#'   library(bacondecomp)
#'
#'   data(castle)
#'
#'   # Response: the log homicide rate. Treatment: `cdl` records the share of
#'   # the year the castle-doctrine law was in effect, so `cdl > 0` gives the
#'   # absorbing 0/1 treatment indicator.
#'   castle$l_homicide <- log(castle$homicide)
#'   castle$treated <- as.integer(castle$cdl > 0)
#'
#'   # On this panel betwfe's bridge penalty selects every cohort out, so the
#'   # estimates and intervals below are all zero.
#'   res <- betwfe(
#'       pdata = castle,
#'       time_var = "year",
#'       unit_var = "state",
#'       treatment = "treated",
#'       response = "l_homicide",
#'       verbose = TRUE)
#'
#'   # Average treatment effect on the treated units (x 100: log points,
#'   # approx. percent)
#'   print(100 * res$att_hat)
#'
#'   # 95% confidence interval for ATT (x 100: log points, approx. percent)
#'
#'   low_att <- 100 * (res$att_hat - qnorm(1 - 0.05 / 2) * res$att_se)
#'   high_att <- 100 * (res$att_hat + qnorm(1 - 0.05 / 2) * res$att_se)
#'
#'   print(c(low_att, high_att))
#'
#'   # Cohort average treatment effects and confidence intervals (x 100: log
#'   # points, approx. percent)
#'
#'   catt_df_pct <- res$catt_df
#'   catt_df_pct[["estimate"]] <- 100 * catt_df_pct[["estimate"]]
#'   catt_df_pct[["se"]] <- 100 * catt_df_pct[["se"]]
#'   catt_df_pct[["ci_low"]] <- 100 * catt_df_pct[["ci_low"]]
#'   catt_df_pct[["ci_high"]] <- 100 * catt_df_pct[["ci_high"]]
#'
#'   catt_df_pct
#' }
#' @export
betwfe <- function(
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
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
	ci_type <- match.arg(ci_type)
	# `lambda_selection` validated downstream by `checkFetwfeInputs()`
	# (collect-all-violations pattern).
	covs <- .process_covs_input(covs)

	covs_orig <- covs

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
	indep_count_data_available <- prep$indep_count_data_available

	rm(prep)

	res <- betwfe_core(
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
		cv_seed = cv_seed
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
		is_fetwfe = FALSE
	)
	return(out)
}

#' Run BETWFE on Simulated Data
#'
#' @description
#' This function runs the bridge-penalized extended two-way fixed effects estimator (\code{betwfe()}) on
#' simulated data. It is simply a wrapper for \code{betwfe()}: it accepts an object of class
#' \code{"FETWFE_simulated"} (produced by \code{simulateData()}) and unpacks the necessary
#' components to pass to \code{betwfe()}. So the outputs match \code{betwfe()}, and the needed inputs
#' match their counterparts in \code{betwfe()}.
#'
#' @param simulated_obj An object of class \code{"FETWFE_simulated"} containing the simulated panel
#' data and design matrix.
#' @param lambda.max (Optional.) Numeric. Used only on the BIC route
#' (`lambda_selection = "bic"`), which selects `lambda` by BIC over a grid. The
#' largest `lambda` in the grid will be `lambda.max`. If no `lambda.max` is
#' provided, one will be selected automatically. The model
#' will be sparse, and ideally all of the following are true at once: the model
#' at `lambda.max` selects close to 0 features, the model at `lambda.min`
#' selects close to `p` features, `nlambda` is large enough so that models are
#' considered at every feasible model size, and `nlambda` is small enough so
#' that the computation doesn't become infeasible. You may
#' want to manually tweak `lambda.max`, `lambda.min`, and `nlambda` to try
#' to achieve these goals, particularly if the selected model size is very
#' close to the model corresponding to `lambda.max` or `lambda.min`, which could
#' indicate that the range of `lambda` values was too narrow. You can use the
#' function outputs `lambda.max_model_size`, `lambda.min_model_size`, and
#' `lambda_star_model_size` to try to assess this. Default is NA.
#' @param lambda.min (Optional.) Numeric. Used only on the BIC route: the
#' smallest `lambda` penalty parameter considered (when `q = 1`, interpreted as
#' the ratio `lambda.min / lambda.max` in `[0, 1)` passed to `glmnet`). See the
#' description of `lambda.max` for details. Default is NA.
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
#' `"cluster"`, as in [betwfe()]; see its `se_type` entry. This wrapper passes
#' the simulator's independent cohort counts (`simulated_obj$indep_counts`) to
#' `betwfe()`, so `"conservative"` gives the same `att_se` as `"default"`.
#' Default is `"default"`.
#' @inheritParams betwfe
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
#'   When standard errors are unavailable (`q = 1`, or a rank-deficient design)
#'   the bounds are `NA` under both settings. Default is `"simultaneous"`.
#' @return An object of class \code{betwfe} containing the following elements:
#' \item{att_hat}{The
#' estimated overall average treatment effect for a randomly selected treated
#' unit.} \item{att_se}{A standard error for the ATT (see `se_type`). `NA` when
#' standard errors were not computed (`calc_ses` is `FALSE`), for example when
#' `q = 1`.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the
#' null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
#' `att_se` is zero or `NA` (e.g., under the bridge solver's selected-out
#' fallback).}
#' \item{att_selected}{Logical scalar; `TRUE` if `att_hat` is not exactly zero,
#' `FALSE` otherwise. BETWFE uses bridge regression directly on the
#' coefficients (rather than on the fused restrictions used by FETWFE); under
#' the bridge oracle property of Kock (2013), `att_selected = FALSE` is an
#' analogous asymptotic statement that the truth is zero under a sparsity
#' assumption different from the one Theorem 6.2 establishes for FETWFE.}
#' \item{catt_hats}{A named vector containing the estimated average treatment
#' effects for each cohort.} \item{catt_ses}{A vector containing the
#' (asymptotically exact, non-conservative) standard errors for the estimated
#' average treatment effects within each cohort, named by cohort. `NA` when
#' `calc_ses` is `FALSE`, for example when `q = 1`.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each
#' cohort conditional on being treated, which was used in calculating `att_hat`.
#' If `indep_counts` was provided, `cohort_probs` was calculated from that;
#' otherwise, it was calculated from the counts of units in each treated
#' cohort in `pdata`.} \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names
#' (`cohort`), average treatment effects (`estimate`), standard errors (`se`),
#' `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), per-cohort
#' p-values (`p_value`), and a `selected` logical flag (`TRUE` when the
#' bridge penalty left the cohort's CATT nonzero). For selected-out cohorts
#' (`selected = FALSE`), `p_value` is `NA`. The `catt_df` S3 class makes
#' `[[` / `$` / `[` access on the pre-1.11.0 Title-Case column names
#' (`Cohort`, `Estimated TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`)
#' `stop()` with a migration message pointing to the new name. See
#' `NEWS.md` for the rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to
#' the treatment effects for each cohort at each time.}
#' \item{treat_int_inds}{The indices of `beta_hat` corresponding to the
#' interactions between the treatment effects for each cohort at each time and
#' the covariates.} \item{sig_eps_sq}{The provided `sig_eps_sq` if both
#' variances were provided, and otherwise the REML estimate.}
#' \item{sig_eps_c_sq}{The provided `sig_eps_c_sq` if both variances were
#' provided, and otherwise the REML estimate.}
#' \item{lambda.max}{The largest `lambda` of the grid used, which
#' is a supplied `lambda.max` only on the BIC route. (This is returned to help
#' with getting a reasonable range of `lambda` values for grid search.)}
#' \item{lambda.max_model_size}{The number of selected features (excluding the
#' always-present intercept) at `lambda.max`.
#' As mentioned above, ideally this value is close to 0.}
#' \item{lambda.min}{The smallest `lambda` of the grid used (in response units),
#' which reflects a supplied `lambda.min` only on the BIC route (for `q = 1`,
#' scaled by `lambda.max`).} \item{lambda.min_model_size}{The
#' number of selected features (excluding the always-present intercept) at
#' `lambda.min`. As mentioned above, ideally this value is close to `p` (under
#' `q = 1`, exact lasso paths allow coefficient dropout and re-entry, so
#' intermediate penalties can select more features than `lambda.min`).}\item{lambda_star}{The value of `lambda` chosen
#' by the method recorded in `lambda_selection`. If this value is close to
#' `lambda.min` or `lambda.max`, that could suggest that the range of
#' `lambda` values should be expanded.}
#' \item{lambda_star_model_size}{The number of selected features (excluding the
#' always-present intercept) in the chosen model. If this value is close to
#' `lambda.max_model_size` or `lambda.min_model_size`, that could suggest that
#' the range of `lambda` values should be expanded.}
#' \item{lambda_selection}{Character scalar; either `"cv"` or `"bic"`.
#' Mirrors the `lambda_selection` argument the user passed.}
#' \item{cv_folds}{Integer scalar; the `cv_folds` value used when
#' `lambda_selection = "cv"`, `NA_integer_` when `lambda_selection = "bic"`.}
#' \item{cv_seed}{Integer scalar; the seed actually fed to `set.seed()`
#' to draw the cross-validation folds. Defaults to
#' `as.integer(N * T)` when the user did not pass a seed. `NA_integer_`
#' when `lambda_selection = "bic"`.}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` / `eventStudy()` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
#' \item{X_ints}{The design matrix created containing all
#' interactions, time and cohort dummies, etc.} \item{y}{The vector of
#' responses, containing `nrow(X_ints)` entries.}
#' \item{X_final}{The GLS-whitened design matrix `X_ints`.}
#' \item{y_final}{The GLS-whitened response `y`, with `p` zeros appended for
#' the ridge penalty when `add_ridge` is `TRUE`.}
#' \item{N}{The final number of units that
#' were in the  data set used for estimation (after any units may have been
#' removed because they were treated in the first time period).} \item{T}{The
#' number of time periods in the final data set.} \item{G}{The final number of
#' treated cohorts that appear in the final data set.} \item{R}{Deprecated alias
#' for \code{G}, retained for backward compatibility; populated with the same
#' value. Use \code{G}. Will be removed in a future release.} \item{d}{The final
#' number of covariate columns used in estimation, counting expanded factor
#' indicators (for example, a numeric covariate plus a three-level factor
#' contributes `d = 3`), after dropping any covariate column that has a missing
#' value in the first time period for at least one retained unit or takes the
#' same first-period value for every retained unit.} \item{p}{The final number of columns in the full
#' set of covariates used to estimate the model.}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{y_mean}{Numeric scalar; mean of the original (pre-centering) response.
#' Stored so `augment()` can return fitted values on the original-response
#' scale.}
#' \item{response_col_name}{Character scalar; the response column name in
#' the original `pdata`. Consumed by `augment.betwfe()`.}
#' \item{time_var, unit_var, treatment}{Character scalars; the corresponding
#' arguments the user passed.}
#' \item{covs}{Character vector; the original `covs` argument (before factor
#' expansion).}
#' \item{internal}{A list containing internal outputs that are typically
#'   not needed for interpretation, packaged here for parity with
#'   `fetwfe()` so downstream consumers can use a single canonical
#'   access path across all four estimator classes (#144). The first
#'   five sub-slots (`X_ints`, `y`, `X_final`, `y_final`, `calc_ses`)
#'   are also duplicated at top level for backward compat;
#'   `variance_components` and `first_year` live only under
#'   `$internal`:
#'   \describe{
#'     \item{X_ints}{The design matrix containing all interactions,
#'       time and cohort dummies, etc. Same value as top-level `X_ints`.}
#'     \item{y}{The vector of responses. Same as top-level `y`.}
#'     \item{X_final}{Same as top-level `X_final`.}
#'     \item{y_final}{The transformed response vector. Same as top-level
#'       `y_final`.}
#'     \item{calc_ses}{Logical indicating whether standard errors were
#'       calculated. Same as top-level `calc_ses`.}
#'     \item{variance_components}{A list exposing the two variance pieces
#'       (`att_var_1`, `att_var_2`) plus package-notation counterparts
#'       (`V_1`, `V_2`), the unit-scaled variance estimators
#'       (`tilde_v_N`, `tilde_v_N_C`, `tilde_v_N_C_pi_hat`,
#'       `tilde_v_N_C_pi_hat_cons`, `tilde_v_N_cons`), and the `NT`-scaled
#'       `hat_v_N = T * tilde_v_N`. The Wald CI is
#'       `[hat_T_N +- qnorm(1-alpha/2) * sqrt(tilde_v_N / N)]` (equivalently
#'       `sqrt(hat_v_N / (N * T))`, Section 6.3 of Faletto 2025). New in
#'       v1.12.0 (issue #141 + #146).}
#'     \item{first_year}{Integer or numeric scalar; the first (earliest)
#'       `time_var` value in the panel after `idCohorts()` processing.
#'       Consumed by `eventStudy()` to map `cohort_probs`' cohort labels
#'       (treatment-start years) to 1-based panel-time-index offsets when
#'       the labels are integer-coercible. New in v1.13.3 (issue #174).}
#'   }
#' }
#' @references
#' Faletto, G (2025). Fused Extended Two-Way Fixed Effects for
#' Difference-in-Differences with Staggered Adoptions.
#' \emph{arXiv preprint arXiv:2312.05985}.
#' \url{https://arxiv.org/abs/2312.05985}.
#'
#' Kock, A. B. (2013). Oracle Efficient Variable Selection in Random and
#' Fixed Effects Panel Data Models. \emph{Econometric Theory}, 29(1),
#' 115-152.
#'
#' @examples
#' \dontrun{
#'   # Generate coefficients
#'   coefs <- genCoefs(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2, seed = 123)
#'
#'   # Simulate data using the coefficients
#'   sim_data <- simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)
#'
#'   result <- betwfeWithSimulatedData(sim_data)
#' }
#'
#' @export
betwfeWithSimulatedData <- function(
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
	ci_type = c("simultaneous", "pointwise")
) {
	# Forward `se_type`/`ci_type` without `match.arg()`: `betwfe()` runs the
	# same `match.arg()` calls, with identical formal defaults.
	# `lambda_selection` is validated downstream by `checkFetwfeInputs()`.
	sim <- .unpack_simulated_obj(simulated_obj)

	res <- betwfe(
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
		ci_type = ci_type
	)

	return(res)
}


#' Core estimation logic for bridge-penalized ETWFE (BETWFE)
#'
#' @description Runs GLS prep (`prep_for_etwfe_regression(..., is_fetwfe = FALSE)`,
#'   untransformed design), bridge selection (`.dispatch_bridge_selection()`),
#'   and CATT/ATT estimation (`getCohortATTsFinal()`, `getTeResultsOLS()`).
#' @param X_ints,y Design matrix and centered response from `prepXints()`.
#' @param in_sample_counts Named cohort count vector (including
#'   `"Never_treated"`).
#' @param indep_counts Optional cohort count vector (default `NA`).
#' @param N,T,d,p,num_treats,first_inds Panel dimensions and treatment layout.
#' @param sig_eps_sq,sig_eps_c_sq Optional known variances (`NA` = estimate).
#' @param lambda.max,lambda.min,nlambda,q Bridge penalty controls (see
#'   [betwfe()]).
#' @param verbose,alpha,add_ridge,se_type,lambda_selection,cv_folds,cv_seed See
#'   [betwfe()]; `se_type` is `"default"` (tight Gaussian under (Psi-IF)),
#'   `"conservative"` (Theorem 6.4(c)), or `"cluster"`.
#' @return List of estimation outputs (`in_sample_att_*`, `indep_att_*`,
#'   `catt_hats`, `catt_ses` — see `?betwfe`, `catt_df`, `beta_hat`,
#'   `treat_inds`, `treat_int_inds`, `*cohort_probs*`, `sig_eps_sq`,
#'   `sig_eps_c_sq`, `lambda.max`, `lambda.min`, `lambda_star` (units: see
#'   `.dispatch_bridge_selection()`) and their `*_model_size`s, `X_ints`, `y`,
#'   `X_final`, `y_final` — see `?betwfe`, `N`, `T`, `G`, `d`, `p`, `calc_ses`,
#'   `cv_seed_used`).
#' @keywords internal
#' @noRd
betwfe_core <- function(
	X_ints,
	y,
	in_sample_counts,
	N,
	T,
	d,
	p,
	num_treats,
	first_inds,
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
	se_type = "default",
	lambda_selection = "cv",
	cv_folds = 10L,
	cv_seed = NULL
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
	lambda_selection <- match.arg(lambda_selection, c("cv", "bic"))
	ret <- check_etwfe_core_inputs(
		in_sample_counts = in_sample_counts,
		N = N,
		T = T,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		indep_counts = indep_counts,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge
	)

	G <- ret$G
	c_names <- ret$c_names
	indep_count_data_available <- ret$indep_count_data_available

	rm(ret)

	res <- prep_for_etwfe_regression(
		verbose = verbose,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		y = y,
		X_ints = X_ints,
		X_mod = X_ints,
		N = N,
		T = T,
		G = G,
		d = d,
		p = p,
		num_treats = num_treats,
		add_ridge = add_ridge,
		first_inds = first_inds,
		in_sample_counts = in_sample_counts,
		indep_count_data_available = indep_count_data_available,
		indep_counts = indep_counts,
		is_fetwfe = FALSE
	)

	X_final_scaled <- res$X_final_scaled
	y_final <- res$y_final
	scale_center <- res$scale_center
	scale_scale <- res$scale_scale
	cohort_probs <- res$cohort_probs
	cohort_probs_overall <- res$cohort_probs_overall
	indep_cohort_probs <- res$indep_cohort_probs
	indep_cohort_probs_overall <- res$indep_cohort_probs_overall
	X_final <- res$X_final
	lambda_ridge <- res$lambda_ridge
	sig_eps_sq <- res$sig_eps_sq
	sig_eps_c_sq <- res$sig_eps_c_sq

	rm(res)

	# BETWFE passes untransformed `X_ints` for BIC SSE (unlike FETWFE's `X_mod`).
	bridge_sel <- .dispatch_bridge_selection(
		lambda_selection = lambda_selection,
		X_final_scaled = X_final_scaled,
		y_final = y_final,
		q = q,
		lambda.max = lambda.max,
		lambda.min = lambda.min,
		nlambda = nlambda,
		cv_folds = cv_folds,
		cv_seed = cv_seed,
		N = N,
		T = T,
		p = p,
		X_mod_bic = X_ints,
		y_bic = y,
		scale_center = scale_center,
		scale_scale = scale_scale,
		verbose = verbose,
		sig_eps_sq = sig_eps_sq
	)
	beta_hat <- bridge_sel$theta_hat
	lambda_star_ind <- bridge_sel$lambda_star_ind
	lambda_star_model_size <- bridge_sel$lambda_star_model_size
	fit <- bridge_sel$fit
	lambda.max <- bridge_sel$lambda.max
	lambda.min <- bridge_sel$lambda.min
	lambda.max_model_size <- bridge_sel$lambda.max_model_size
	lambda.min_model_size <- bridge_sel$lambda.min_model_size
	cv_seed_used <- bridge_sel$cv_seed_used

	lambda_star <- fit$lambda[lambda_star_ind]

	stopifnot(length(c_names) == G)

	ti <- .compute_treat_inds(
		G = G,
		T = T,
		d = d,
		num_treats = num_treats,
		p = p
	)
	treat_inds <- ti$treat_inds
	treat_int_inds <- ti$treat_int_inds

	# `lambda_star_model_size` excludes the intercept (0 = intercept-only).
	if (lambda_star_model_size == 0 && all(beta_hat[2:(p + 1)] == 0)) {
		return(.build_selected_out_result(
			message_text = "No features selected (or only intercept); all treatment effects estimated to be 0.",
			verbose = verbose,
			G = G,
			c_names = c_names,
			q = q,
			beta_hat = beta_hat[2:(p + 1)],
			treat_inds = treat_inds,
			treat_int_inds = treat_int_inds,
			cohort_probs = cohort_probs,
			indep_cohort_probs = indep_cohort_probs,
			cohort_probs_overall = cohort_probs_overall,
			indep_cohort_probs_overall = indep_cohort_probs_overall,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			lambda.max = lambda.max,
			lambda.max_model_size = lambda.max_model_size,
			lambda.min = lambda.min,
			lambda.min_model_size = lambda.min_model_size,
			lambda_star = lambda_star,
			lambda_star_model_size = lambda_star_model_size,
			X_ints = X_ints,
			y = y,
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			d = d,
			p = p,
			cv_seed_used = cv_seed_used
		))
	}

	beta_hat_slopes <- beta_hat[2:(p + 1)]

	sel_feat_inds <- which(beta_hat_slopes != 0)

	sel_treat_inds <- sel_feat_inds[sel_feat_inds %in% treat_inds]

	stopifnot(length(sel_treat_inds) == length(unique(sel_treat_inds)))
	stopifnot(length(sel_treat_inds) <= length(sel_feat_inds))
	stopifnot(length(sel_treat_inds) <= length(treat_inds))
	stopifnot(is.integer(sel_treat_inds) | is.numeric(sel_treat_inds))

	beta_hat_treat_block = beta_hat_slopes[treat_inds]
	sel_treat_inds_shifted <- which(beta_hat_treat_block != 0)

	stopifnot(all(sel_treat_inds_shifted >= 1))
	stopifnot(all(sel_treat_inds_shifted <= num_treats))

	if (length(sel_treat_inds_shifted) == 0) {
		if (add_ridge) {
			lambda_ridge <- ifelse(is.na(lambda_ridge), 0, lambda_ridge)
			beta_hat_slopes <- beta_hat_slopes * (1 + lambda_ridge)
		}

		return(.build_selected_out_result(
			message_text = "No treatment features selected; all treatment effects estimated to be 0.",
			verbose = verbose,
			G = G,
			c_names = c_names,
			q = q,
			beta_hat = beta_hat_slopes,
			treat_inds = treat_inds,
			treat_int_inds = treat_int_inds,
			cohort_probs = cohort_probs,
			indep_cohort_probs = indep_cohort_probs,
			cohort_probs_overall = cohort_probs_overall,
			indep_cohort_probs_overall = indep_cohort_probs_overall,
			sig_eps_sq = sig_eps_sq,
			sig_eps_c_sq = sig_eps_c_sq,
			lambda.max = lambda.max,
			lambda.max_model_size = lambda.max_model_size,
			lambda.min = lambda.min,
			lambda.min_model_size = lambda.min_model_size,
			lambda_star = lambda_star,
			lambda_star_model_size = lambda_star_model_size,
			X_ints = X_ints,
			y = y,
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			d = d,
			p = p,
			cv_seed_used = cv_seed_used
		))
	}

	beta_hat <- beta_hat_slopes

	# Elastic-net rescaling: multiply naive slopes by `1 + lambda_ridge`.
	if (add_ridge) {
		lambda_ridge <- ifelse(is.na(lambda_ridge), 0, lambda_ridge)

		beta_hat <- beta_hat * (1 + lambda_ridge)
	}

	tes <- beta_hat[treat_inds]

	stopifnot(length(tes) <= num_treats)

	stopifnot(all(beta_hat_slopes[treat_inds][sel_treat_inds_shifted] != 0))
	stopifnot(all(
		beta_hat_slopes[treat_inds][setdiff(
			1:num_treats,
			sel_treat_inds_shifted
		)] ==
			0
	))

	stopifnot(length(first_inds) == G)
	stopifnot(max(first_inds) <= num_treats)

	stopifnot(length(sel_feat_inds) > 0)
	stopifnot(length(sel_treat_inds_shifted) > 0)

	res <- getCohortATTsFinal(
		X_final = X_final,
		sel_feat_inds = sel_feat_inds,
		treat_inds = treat_inds,
		num_treats = num_treats,
		first_inds = first_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		c_names = c_names,
		tes = tes,
		sig_eps_sq = sig_eps_sq,
		G = G,
		N = N,
		T = T,
		fused = FALSE,
		calc_ses = q < 1,
		include_selected = TRUE,
		alpha = alpha,
		se_type = se_type,
		y_final = y_final
	)

	cohort_te_df <- res$cohort_te_df
	cohort_tes <- res$cohort_tes
	cohort_te_ses <- res$cohort_te_ses
	psi_mat <- res$psi_mat
	gram_inv <- res$gram_inv
	calc_ses <- res$calc_ses
	sandwich_full <- res$sandwich_full
	treat_block_mask <- res$treat_block_mask

	rm(res)

	att_pair <- .compute_att_pair(
		te_fn_name = "getTeResultsOLS",
		base_args = list(
			sig_eps_sq = sig_eps_sq,
			N = N,
			T = T,
			G = G,
			num_treats = num_treats,
			cohort_tes = cohort_tes,
			psi_mat = psi_mat,
			gram_inv = gram_inv,
			tes = tes[sel_treat_inds_shifted],
			calc_ses = calc_ses,
			se_type = se_type,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask
		),
		in_sample_probs = list(
			cohort_probs = cohort_probs,
			cohort_probs_overall = cohort_probs_overall
		),
		indep_probs_args = list(
			cohort_probs = indep_cohort_probs,
			cohort_probs_overall = indep_cohort_probs_overall
		),
		indep_count_data_available = indep_count_data_available,
		assert_att_se = (q < 1) & calc_ses,
		indep_precheck = function() {
			stopifnot(nrow(psi_mat) == length(tes[sel_treat_inds_shifted]))
		}
	)

	in_sample_att_hat <- att_pair$in_sample_att_hat
	in_sample_att_se <- att_pair$in_sample_att_se
	in_sample_att_se_no_prob <- att_pair$in_sample_att_se_no_prob
	in_sample_att_var_1 <- att_pair$in_sample_att_var_1
	in_sample_att_var_2 <- att_pair$in_sample_att_var_2
	indep_att_hat <- att_pair$indep_att_hat
	indep_att_se <- att_pair$indep_att_se
	indep_att_var_1 <- att_pair$indep_att_var_1
	indep_att_var_2 <- att_pair$indep_att_var_2

	return(list(
		in_sample_att_hat = in_sample_att_hat,
		in_sample_att_se = in_sample_att_se,
		in_sample_att_se_no_prob = in_sample_att_se_no_prob,
		in_sample_att_var_1 = in_sample_att_var_1,
		in_sample_att_var_2 = in_sample_att_var_2,
		indep_att_hat = indep_att_hat,
		indep_att_se = indep_att_se,
		indep_att_var_1 = indep_att_var_1,
		indep_att_var_2 = indep_att_var_2,
		catt_hats = cohort_tes,
		catt_ses = cohort_te_ses,
		catt_df = cohort_te_df,
		beta_hat = beta_hat,
		treat_inds = treat_inds,
		treat_int_inds = treat_int_inds,
		cohort_probs = cohort_probs,
		indep_cohort_probs = indep_cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		indep_cohort_probs_overall = indep_cohort_probs_overall,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		lambda.max = lambda.max,
		lambda.max_model_size = lambda.max_model_size,
		lambda.min = lambda.min,
		lambda.min_model_size = lambda.min_model_size,
		lambda_star = lambda_star,
		lambda_star_model_size = lambda_star_model_size,
		X_ints = X_ints,
		y = y,
		X_final = X_final,
		y_final = y_final,
		N = N,
		T = T,
		G = G,
		d = d,
		p = p,
		calc_ses = calc_ses,
		cv_seed_used = cv_seed_used
	))
}
