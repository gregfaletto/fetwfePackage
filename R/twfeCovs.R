#' @title Two-way fixed effects with covariates and a single pooled treatment
#' effect per cohort
#'
#' @description **WARNING: This function should NOT be used for estimation. It
#' is a biased estimator of treatment effects.** Implementation of two-way fixed
#' effects with covariates and a single pooled treatment effect per cohort.
#' Estimates overall ATT as well as CATT (cohort average treatment effects on
#' the treated units). It is implemented only for the sake of the simulation
#' studies in Faletto (2025). This estimator is only unbiased under the
#' assumptions that treatment effects are homogeneous across covariates and are
#' identical within cohorts across all times since treatment.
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
#' probabilities that weight the overall ATT come from these counts instead of
#' from `pdata`. The counts describe the panel the estimator fits: units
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
#' `lme4::lmer` (Bates et al. 2015; Patterson & Thompson 1971). Default is NA.
#' @param sig_eps_c_sq (Optional.) Numeric; the variance of the unit-level IID
#' noise (random effects) assumed to apply to each observation. See Section 2 of
#' Faletto (2025) for details. It is best to provide this variance and
#' `sig_eps_sq` if both are known (for example, if you are using simulated
#' data); if this variance is unknown, this argument can be omitted, and the
#' variance will be estimated by REML via `lme4::lmer` on the
#' linear mixed-effects model `y ~ X + (1 | unit)` (Bates et al. 2015;
#' Patterson & Thompson 1971). Default is NA.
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
#' `sqrt(att_var_1 + att_var_2)`, using least squares on `twfeCovs()`'s
#' GLS-whitened model. This is asymptotically exact for the package's default
#' cohort sample-proportions estimator when that model holds (see the
#' Description of [twfeCovs()]) (shown in a revision of Faletto (2025) in
#' preparation; see `vignette("inference_vignette")`); `"conservative"` returns
#' the Cauchy-Schwarz upper bound, which arXiv v4 of Faletto (2025) proves for
#' cohort weights estimated on the same data (Theorems 6.4(c) and C.1(h)) (only needed when
#' the propensity-score estimator uses outcome residuals). Supplying
#' `indep_counts` makes `"conservative"` give the same standard error as
#' `"default"` (Theorem 6.4(b)). `"cluster"` is an
#' *experimental* unit-clustered Liang-Zeger sandwich SE (see the companion
#' vignette `inference_vignette` for the formula, the assumptions, and the
#' theory-pending caveat).
#' Default is `"default"`. v1.12.0 introduced the tight Gaussian default;
#' versions <= 1.11.7 used the conservative Cauchy-Schwarz formula as
#' the default.
#' @param ci_type Character; one of `"simultaneous"` (default) or
#'   `"pointwise"`. Controls the confidence-interval bounds reported for the
#'   cohort-specific ATTs (in `catt_df`). `"simultaneous"` reports parametric
#'   simultaneous (family-wise, uniform) bands computed via [simultaneousCIs()]:
#'   the band covers all cohort effects jointly with probability `1 - alpha`,
#'   matching the default presentation of `did::aggte(cband = TRUE)`.
#'   `"pointwise"` reports per-effect Wald intervals (each covers its own
#'   effect with probability `1 - alpha`, no joint guarantee --- the behavior
#'   of versions <= 1.15.1). Both the interval bounds and the
#'   per-cohort p-values (`p_value`) follow `ci_type` (single-step
#'   multiplicity-adjusted under `"simultaneous"` --- Bonferroni under
#'   `se_type = "conservative"` without `indep_counts` --- and per-cohort Wald
#'   under `"pointwise"`; #200); the standard errors (`se`) are the same under
#'   both settings. `twfeCovs` estimates a single pooled effect per cohort, so
#'   only the cohort family is affected (it has no event-study surface). When
#'   standard errors are unavailable (e.g., a rank-deficient design) the bounds
#'   are `NA` under both settings. Default is `"simultaneous"`.
#' @return An object of class \code{twfeCovs} containing the following elements:
#' \item{att_hat}{The
#' estimated overall average treatment effect for a randomly selected treated
#' unit.} \item{att_se}{A standard error for the ATT. If the Gram matrix is not
#' invertible, this will be NA.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the
#' null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
#' `att_se` is zero or `NA`. Standard post-OLS interpretation; `twfeCovs` does
#' not perform selection.}
#' \item{catt_hats}{A named vector containing the
#' estimated average treatment effects for each cohort.} \item{catt_ses}{A
#' vector containing the (asymptotically exact) standard errors for
#' the estimated average treatment effects within each cohort, named by cohort
#' when they were computed. If the Gram matrix is not invertible, the entries
#' are NA.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each
#' cohort conditional on being treated, which was used in calculating `att_hat`.
#' If `indep_counts` was provided, `cohort_probs` was calculated from that;
#' otherwise, it was calculated from the counts of units in each treated
#' cohort in `pdata`.} \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names
#' (`cohort`), average treatment effects (`estimate`), standard errors (`se`),
#' `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), and
#' per-cohort p-values (`p_value`). No `selected` column; `twfeCovs` does
#' not perform selection. The `catt_df` S3 class makes `[[` / `$` / `[`
#' access on the pre-1.11.0 Title-Case column names (`Cohort`, `Estimated
#' TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`) `stop()` with a
#' migration message pointing to the new name. See `NEWS.md` for the
#' rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to
#' the treatment effects for each cohort.}
#' \item{treat_int_inds}{Always `NULL` for `twfeCovs()`, which fits one pooled
#' effect per cohort with no covariate-by-treatment interactions (retained as a
#' slot for parity with the sibling estimator classes).} \item{sig_eps_sq}{The provided `sig_eps_sq` if both
#' variances were provided, and otherwise the REML estimate.}
#' \item{sig_eps_c_sq}{The provided `sig_eps_c_sq` if both variances were
#' provided, and otherwise the REML estimate.}
#' \item{X_ints}{The design matrix created containing all
#' interactions, time and cohort dummies, etc.} \item{y}{The vector of
#' responses, containing `nrow(X_ints)` entries.}
#' \item{X_final}{The GLS-whitened design matrix of `twfeCovs()`'s model,
#' which has one treatment column per cohort.}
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
#' \item{y_mean}{Numeric scalar; mean of the original (pre-centering) response,
#' retained for slot parity with the sibling estimator classes (`augment()` is
#' intentionally not defined for `twfeCovs` objects).}
#' \item{response_col_name}{Character scalar; the response column name in the
#' original `pdata`, retained for slot parity with the sibling estimator classes
#' (`augment()` is intentionally not defined for `twfeCovs` objects and raises
#' an error).}
#' \item{time_var, unit_var, treatment}{Character scalars; the corresponding
#' arguments the user passed.}
#' \item{covs}{Character vector; the original `covs` argument (before factor
#' expansion).}
#' \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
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
#'       `time_var` value in the panel after `idCohorts()` processing. Read by
#'       `simultaneousCIs()` to map cohort labels to panel-time offsets
#'       (`eventStudy()` does not accept `twfeCovs` objects).}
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
#' Patterson, H. D., & Thompson, R. (1971). Recovery of inter-block
#' information when block sizes are unequal. \emph{Biometrika}, 58(3),
#' 545-554.
#'
#' Pinheiro, J. C., & Bates, D. M. (2000). \emph{Mixed-Effects Models in
#' S and S-PLUS}. Springer.
#' @examples
#' \dontrun{
#' library(bacondecomp)
#'
#' data(castle)
#'
#' # Response: the log homicide rate. Treatment: `cdl` records the share of
#' # the year the castle-doctrine law was in effect, so `cdl > 0` gives the
#' # absorbing 0/1 treatment indicator.
#' castle$l_homicide <- log(castle$homicide)
#' castle$treated <- as.integer(castle$cdl > 0)
#'
#' res <- twfeCovs(
#'     pdata = castle,
#'     time_var = "year",
#'     unit_var = "state",
#'     treatment = "treated",
#'     response = "l_homicide",
#'     verbose = TRUE)
#'
#' # Print results
#' print(res, max_cohorts = Inf)
#' }
#' @export
twfeCovs <- function(
	pdata,
	time_var,
	unit_var,
	treatment,
	response,
	covs = c(),
	indep_counts = NA,
	sig_eps_sq = NA,
	sig_eps_c_sq = NA,
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE,
	allow_no_never_treated = TRUE,
	se_type = "default",
	ci_type = c("simultaneous", "pointwise")
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
	ci_type <- match.arg(ci_type)

	# Normalize `covs` to a character vector if a one-sided formula was
	# supplied (#28).
	covs <- .process_covs_input(covs)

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
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		allow_no_never_treated = allow_no_never_treated,
		estimator_type = "etwfe"
	)

	.assemble_ols_estimator(
		prep = prep,
		core_fn = twfeCovs_core,
		validator_fn = .validate_twfeCovs,
		class_name = "twfeCovs",
		field_order = "twfeCovs",
		indep_counts = indep_counts,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		se_type = se_type,
		ci_type = ci_type,
		response = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs_orig = covs_orig
	)
}


#' Run twfeCovs on Simulated Data
#'
#' @description
#' This function runs the two-way fixed effects estimator with covariates, fit by least squares
#' (\code{twfeCovs()}), on simulated data. It is simply a wrapper for \code{twfeCovs()}: it accepts an object of class
#' \code{"FETWFE_simulated"} (produced by \code{simulateData()}) and unpacks the necessary
#' components to pass to \code{twfeCovs()}. So the outputs match \code{twfeCovs()}, and the needed inputs
#' match their counterparts in \code{twfeCovs()}.
#'
#' @param simulated_obj An object of class \code{"FETWFE_simulated"} containing the simulated panel
#' data and design matrix.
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
#' `"cluster"`, as in [twfeCovs()]; see its `se_type` entry. This wrapper
#' passes the simulator's independent cohort counts
#' (`simulated_obj$indep_counts`) to `twfeCovs()`, so `"conservative"` gives
#' the same `att_se` as `"default"`. Default is `"default"`.
#' @param ci_type Character; one of `"simultaneous"` (default) or
#'   `"pointwise"`. Controls the confidence-interval bounds reported for the
#'   cohort-specific ATTs (in `catt_df`). `"simultaneous"` reports parametric
#'   simultaneous (family-wise, uniform) bands computed via [simultaneousCIs()]:
#'   the band covers all cohort effects jointly with probability `1 - alpha`,
#'   matching the default presentation of `did::aggte(cband = TRUE)`.
#'   `"pointwise"` reports per-effect Wald intervals (each covers its own
#'   effect with probability `1 - alpha`, no joint guarantee --- the behavior
#'   of versions <= 1.15.1). Both the interval bounds and the
#'   per-cohort p-values (`p_value`) follow `ci_type` (single-step
#'   multiplicity-adjusted under `"simultaneous"` --- this wrapper passes
#'   `indep_counts`, so `"conservative"` gives the same p-values as `"default"`
#'   --- and per-cohort Wald under `"pointwise"`; #200); the standard errors
#'   (`se`) are the same under both settings. `twfeCovs` estimates a single
#'   pooled effect per cohort, so only the cohort family is affected (it has no
#'   event-study surface). When standard errors are unavailable (e.g., a
#'   rank-deficient design) the bounds are `NA` under both settings. Default is
#'   `"simultaneous"`.
#' @return An object of class \code{twfeCovs} containing the following elements:
#' \item{att_hat}{The
#' estimated overall average treatment effect for a randomly selected treated
#' unit.} \item{att_se}{A standard error for the ATT (see `se_type`). If the
#' Gram matrix is not invertible, this will be NA.}
#' \item{att_p_value}{A two-sided p-value for the overall ATT against the
#' null `H_0: tau = 0`, computed as `2 * pnorm(-|att_hat / att_se|)`. `NA` if
#' `att_se` is zero or `NA`. Standard post-OLS interpretation; `twfeCovs` does
#' not perform selection.}
#' \item{catt_hats}{A named vector containing the estimated average treatment
#' effects for each cohort.} \item{catt_ses}{A vector containing the
#' (asymptotically exact, non-conservative) standard errors for the estimated
#' average treatment effects within each cohort, named by cohort when they were
#' computed. If the Gram matrix is not invertible, the entries are NA.}
#' \item{cohort_probs}{A vector of the estimated probabilities of being in each
#' cohort conditional on being treated, which was used in calculating `att_hat`.
#' If `indep_counts` was provided, `cohort_probs` was calculated from that;
#' otherwise, it was calculated from the counts of units in each treated
#' cohort in `pdata`.} \item{catt_df}{A data frame (with S3 class `c("catt_df", "data.frame")`) displaying the cohort names
#' (`cohort`), average treatment effects (`estimate`), standard errors (`se`),
#' `1 - alpha` confidence interval bounds (`ci_low`, `ci_high`), and
#' per-cohort p-values (`p_value`). No `selected` column; `twfeCovs` does
#' not perform selection. The `catt_df` S3 class makes `[[` / `$` / `[`
#' access on the pre-1.11.0 Title-Case column names (`Cohort`, `Estimated
#' TE`, `SE`, `ConfIntLow`, `ConfIntHigh`, `P_value`) `stop()` with a
#' migration message pointing to the new name. See `NEWS.md` for the
#' rename table.}
#' \item{beta_hat}{The full vector of estimated coefficients.}
#' \item{treat_inds}{The indices of `beta_hat` corresponding to
#' the treatment effects for each cohort.}
#' \item{treat_int_inds}{Always `NULL` for `twfeCovs()`, which fits one pooled
#' effect per cohort with no covariate-by-treatment interactions (retained as a
#' slot for parity with the sibling estimator classes).} \item{sig_eps_sq}{The provided `sig_eps_sq` if both
#' variances were provided, and otherwise the REML estimate.}
#' \item{sig_eps_c_sq}{The provided `sig_eps_c_sq` if both variances were
#' provided, and otherwise the REML estimate.}
#' \item{X_ints}{The design matrix created containing all
#' interactions, time and cohort dummies, etc.} \item{y}{The vector of
#' responses, containing `nrow(X_ints)` entries.}
#' \item{X_final}{The GLS-whitened design matrix of `twfeCovs()`'s model,
#' which has one treatment column per cohort.}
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
#' \item{calc_ses}{Logical indicating whether standard errors were calculated.}
#' \item{cohort_probs_overall}{A vector of the estimated cohort probabilities
#' on the overall sample (treated and untreated), used in computing the
#' variance of the overall ATT.}
#' \item{indep_counts_used}{Logical scalar; `TRUE` if a valid `indep_counts`
#' argument was provided, so the cohort probabilities came from it, and
#' `FALSE` otherwise.}
#' \item{se_type}{Character scalar; the `se_type` argument the user passed
#' (`"default"`, `"conservative"`, or `"cluster"`).}
#' \item{alpha}{The alpha level used for confidence intervals.}
#' \item{ci_type}{Character scalar; the `ci_type` argument the user passed (`"simultaneous"` or `"pointwise"`), controlling whether the reported `catt_df` confidence-interval bounds are simultaneous (family-wise) or pointwise.}
#' \item{catt_band_applied}{Logical scalar; `TRUE` when the fit-time cohort-family simultaneous band was computed and written into `catt_df`, and `FALSE` otherwise --- including when `ci_type = "pointwise"`, when standard errors were unavailable, and when the band construction degraded. It records only whether the band was applied: it does not imply the band is wider than the pointwise interval (they coincide when fewer than two effects have positive variance) and does not imply the band is informative (a degenerate fit can carry an all-zero band with `TRUE`).}
#' \item{y_mean}{Numeric scalar; mean of the original (pre-centering) response,
#' retained for slot parity with the sibling estimator classes (`augment()` is
#' intentionally not defined for `twfeCovs` objects).}
#' \item{response_col_name}{Character scalar; the response column name in the
#' original `pdata`, retained for slot parity with the sibling estimator classes
#' (`augment()` is intentionally not defined for `twfeCovs` objects and raises
#' an error).}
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
#'       `time_var` value in the panel after `idCohorts()` processing. Read by
#'       `simultaneousCIs()` to map cohort labels to panel-time offsets
#'       (`eventStudy()` does not accept `twfeCovs` objects).}
#'   }
#' }
#'
#' The returned object is an S3-classed \code{"twfeCovs"} list with
#' \code{print()}, \code{summary()}, \code{coef()}, \code{tidy()},
#' \code{glance()}, and \code{simultaneousCIs()} methods, matching the three
#' sibling estimators. \code{plot()} is intentionally not defined --- \code{twfeCovs()}
#' estimates one pooled effect per cohort, so there is no per-(cohort, time) /
#' event-study structure to plot. \code{augment()} is intentionally not defined ---
#' the coefficient vector lives in a reduced cohort-level basis that
#' \code{augment()}'s fitted-value path does not match. Both raise an
#' informative error (#58).
#'
#' @examples
#' \dontrun{
#'   # Generate coefficients
#'   coefs <- genCoefs(G = 5, T = 30, d = 12, density = 0.1, eff_size = 2, seed = 123)
#'
#'   # Simulate data using the coefficients
#'   sim_data <- simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 123)
#'
#'   result <- twfeCovsWithSimulatedData(sim_data)
#' }
#'
#' @export
twfeCovsWithSimulatedData <- function(
	simulated_obj,
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE,
	allow_no_never_treated = TRUE,
	se_type = "default",
	ci_type = c("simultaneous", "pointwise")
) {
	# `se_type` and `ci_type` are deliberately forwarded without `match.arg()`:
	# `twfeCovs()` runs the same calls on them, so repeating them
	# here would validate each argument twice. Partial matches ("conserv",
	# "point") and the untouched length-2 `ci_type` default both resolve
	# identically downstream, because the callee's formal defaults are
	# byte-identical to this wrapper's. Do not restore them (#440).

	sim <- .unpack_simulated_obj(simulated_obj)

	res <- twfeCovs(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		indep_counts = sim$indep_counts,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		allow_no_never_treated = allow_no_never_treated,
		se_type = se_type,
		ci_type = ci_type
	)

	return(res)
}


#' twfeCovs OLS estimator core (thin wrapper over `.ols_estimator_core()`)
#'
#' Forwards to [.ols_estimator_core()] with the collapsed one-effect-per-cohort
#' twfeCovs basis (`is_twfe_covs = TRUE`); see that function for the full
#' contract and return value. Unified with `etwfe_core()` in #327. Retained as a
#' named function because `twfeCovs()` passes it as `core_fn` to
#' `.assemble_ols_estimator()`.
#' @keywords internal
#' @noRd
twfeCovs_core <- function(...) {
	.ols_estimator_core(..., is_twfe_covs = TRUE)
}
