# Debiased overall-ATT accessor: Theorem `debiased.att.thm` (eqs
# `debiased.att.def` / `debiased.ols.identity` / `debiased.att.se`).

#' Plug-in cohort-weight variance V2 (without Omega)
#'
#' @description `V2 = (1/N_tau) sum_g pi_hat_g (catt_g - att)^2` (eq
#'   `debiased.att.se`). Used when `fit` carries no `att_var_2` (`gls = FALSE`).
#' @param fit A fitted `fetwfe` object.
#' @return Numeric scalar; plug-in V2.
#' @keywords internal
#' @noRd
.plugin_v2 <- function(fit) {
	att <- fit$att_hat
	pi_g <- fit$cohort_probs
	catt <- fit$catt_df$estimate
	N_tau <- round(sum(fit$cohort_probs_overall) * fit$N)
	if (
		!is.numeric(att) ||
			length(att) != 1L ||
			is.na(att) ||
			!is.numeric(pi_g) ||
			!is.numeric(catt) ||
			length(pi_g) != length(catt) ||
			length(pi_g) == 0L ||
			anyNA(pi_g) ||
			anyNA(catt) ||
			!is.numeric(N_tau) ||
			length(N_tau) != 1L ||
			is.na(N_tau) ||
			N_tau <= 0
	) {
		stop(
			"debiasedATT(): could not compute the plug-in cohort-weight variance ",
			"(V2) from the fit (missing `catt_df` / `cohort_probs` / `att_hat`). ",
			"Re-fit with a current version of fetwfe().",
			call. = FALSE
		)
	}
	sum(pi_g * (catt - att)^2) / N_tau
}

#' Debiased overall-ATT with a uniformly-valid standard error
#'
#' @description
#' Computes a *debiased* estimate of the overall average treatment effect on the
#' treated (ATT) from a fitted [fetwfe()] object, together with a
#' uniformly-valid standard error. This is a complement to the fused plug-in
#' interval reported on the fit (`fit$att_hat` / `fit$att_se`): the fused SE is
#' the within-selection variance and tends to *under-cover* the aggregated
#' overall ATT (it omits the between-selection term), whereas `debiasedATT()`
#' returns an interval with asymptotically nominal coverage at roughly the
#' efficiency of unrestricted ETWFE.
#'
#' The debiased point estimate **differs** from the fused `fit$att_hat`: when
#' `p < NT` and the centered design has full column rank, by the OLS identity
#' (paper eq. `debiased.ols.identity`) it equals the unrestricted ETWFE/OLS
#' estimate in the ATT direction, up to a numerical ridge (see Assumptions). You
#' therefore get a dual offering --- `fit$att_hat` / `fit$att_se` (fused,
#' efficient, pointwise) and
#' `debiasedATT(fit)` (debiased, ETWFE-efficient, uniformly valid). It is exposed
#' as a separate accessor (rather than a `se_type` option) precisely because the
#' debiased SE accompanies a different point estimate than the fused one.
#'
#' When `p >= NT` the unrestricted ETWFE is infeasible, so the OLS identity no
#' longer applies; the accessor instead builds the debiasing direction by a
#' nodewise (desparsified-lasso) relaxed inverse (**Theorem
#' `debiased.highdim.thm`** of Faletto (2025)). The point estimate, SE formula,
#' and return value are otherwise identical --- "one estimator, two regimes."
#' The high-dimensional overall-ATT interval is **uniformly valid** under that
#' theorem, and its coverage is near nominal in simulations whose treatment
#' effects do not vary with the covariates (0.94 at
#' the `p >= NT` anchor of Faletto (2025), robust across the nodewise penalty
#' scales studied); see Assumptions.
#'
#' @details
#' The standard error has three channels that **add** under marginal cohort
#' assignment / Assumption (Psi-IF): a regression (outcome) channel,
#' per-unit-clustered; a cohort-weight channel for the sampling noise in the
#' estimated cohort weights; and a cohort-mean channel for the sampling noise in
#' the covariate means at which the treatment interactions are centered (0
#' without covariates; see `att_se` in [fetwfe()]). See *Assumptions* below.
#'
#' The cohort-weight channel is the fit's own plug-in propensity variance
#' (`att_var_2`), the same quantity `fit$att_se` uses --- so it automatically
#' carries the correct single-sample formula and, for `indep_counts` fits, the
#' two-sample formula (the weight channel concerns the estimated cohort weights,
#' not the selection, so it is shared by the fused and debiased estimators). The
#' fit's `se_type` does **not** affect the regression channel ---
#' `debiasedATT()` always computes its own per-unit-clustered version. Fits made
#' with `add_ridge = TRUE` are **not** supported (the ridge-augmented design and
#' post-fit un-shrink are outside the validated construction); the accessor errors
#' on them.
#'
#' Per-cohort weights and treatment-cell indices are built from the fit's actual
#' adoption offsets via `.resolve_cohort_offsets_and_first_inds()` and
#' `diff(c(first_inds, num_treats + 1L))`, rather than `getFirstInds(G, T)`,
#' which assumes consecutive adoption cohorts and mis-assigns cells on scattered
#' panels such as `bacondecomp::divorce` (#318).
#'
#' @section Assumptions:
#' The uniformly-valid SE relies on the hypotheses of paper Theorem
#' `debiased.att.thm`:
#' \itemize{
#'   \item **Marginal cohort assignment / (Psi-IF).** Cohort membership is
#'     independent of the outcome noise, so the regression channel is
#'     uncorrelated with the other two, and the channels add. The package's default
#'     cohort weight estimator (sample proportions) satisfies this. Under *confounded*
#'     assignment (cohort membership correlated with treatment-effect
#'     heterogeneity) the channels correlate and the additive SE can
#'     mis-state uncertainty; a combined per-unit score is then required (not yet
#'     implemented).
#'   \item **Correctly specified conditional mean** of the outcome.
#'     Neyman-orthogonality removes first-order sensitivity to the selected
#'     nuisance coefficients, but not to mean-misspecification. The regression
#'     channel is the unit-clustered sandwich, valid as the number of units
#'     `N -> infinity` with **no** model for within-unit dependence (so a
#'     `gls = FALSE` fit, which skips GLS whitening, yields a valid cluster-robust
#'     SE; #307, paper Decision D1).
#'   \item **(Low-dimensional `p < NT` only) Asymptotically negligible ridge,**
#'     `lambda = o((NT)^(-1/2))` (the theoretical condition; the leading case is
#'     the exact inverse `lambda = 0`). The implementation does **not** use a
#'     vanishing schedule --- it adds a fixed numerical stabilizer
#'     `lambda = 1e-6 * mean(diag(Sigma))` to the Gram before solving. The same
#'     `lambda` is added for every column, so a covariate in very large or very
#'     small units can make it pull the estimate back toward the fused one
#'     (#512).
#'   \item **Growing number of clusters,** `N -> infinity`. The CLT is over the
#'     `N` independent units, not the `NT` rows. With few treated units the
#'     cluster approximation is poor and the interval can under-cover; a genuine
#'     few-clusters correction (a restricted wild-cluster bootstrap-t or a
#'     CR2-type analytic adjustment, #361) is future work. The
#'     `method = "bootstrap"` option does *not* remedy this (see its
#'     documentation).
#'   \item **Regularity / two regimes.** When `p < NT`, Theorem
#'     `debiased.att.thm` assumes the limiting full design Gram is nonsingular;
#'     in a sample, the exact inverse needs the full-rank condition stated in the
#'     Description, and the accessor then reduces to debiased ETWFE.
#'     When `p >= NT` (the high-dimensional FETWFE theory) the Gram is singular and the
#'     direction is the **nodewise (desparsified-lasso) relaxed inverse** of
#'     equation `debiased.highdim.v` (the same estimate and SE, only `v` differs
#'     --- "one estimator, two regimes"); it requires sparsity
#'     (`s_N log(p_N) / sqrt(N) -> 0`), a restricted-eigenvalue condition over
#'     sparse cones, `||v*||_1 = O(1)`, and a bounded limiting variance
#'     `a' Sigma_theta^(-1) a`. The high-dimensional branch realizes **Theorem
#'     `debiased.highdim.thm`** (Faletto 2025) with the theory-scaled penalty; its
#'     overall-ATT interval is **uniformly valid**, with coverage near nominal in
#'     simulations whose treatment effects do not vary with the covariates (0.94
#'     at the `p >= NT` anchor, robust across the nodewise penalty scales
#'     studied). If the effects do vary with the covariates, the lasso shrinks the
#'     estimated interactions toward zero, so `var_means` is too small and the
#'     interval can under-cover. Inspect the returned `feasibility` /
#'     `converged` diagnostics to confirm the per-fit nodewise directions are
#'     well-behaved.
#' }
#'
#' The two regimes use different nuisances. The **fixed-`p`** branch uses the
#' fit's bridge (`q < 1`) `theta_hat`: Theorem `debiased.att.thm` needs only
#' *consistency* of the nuisance, and with the exact inverse this is the OLS
#' identity. The **high-dimensional** branch instead fits an internal `q = 1`
#' fused lasso (`glmnet::cv.glmnet(..., alpha = 1)`, CV-selected `lambda`; #617)
#' as the nuisance, because the high-dimensional FETWFE theory controls the
#' orthogonalization remainder through the nuisance's `l1` *rate*
#' (`||theta_hat - theta*||_1 = O_p(s_N lambda_theta)`) --- the rate the `q = 1`
#' fused lasso enjoys under a restricted-eigenvalue condition (the standard
#' desparsified-lasso rate; cf. Negahban et al. 2012), the `p >= NT` extension
#' the paper points to; the `q < 1` bridge is super-efficient / non-uniform ---
#' the wrong nuisance for a uniformly-valid CI (#303). The
#' *input* fit must still be `q < 1` (it supplies the cohort-weight variance
#' channel `att_var_2`); only the high-dimensional debiasing nuisance is `q = 1`.
#' That nuisance's cross-validation uses a fixed, data-derived seed, so it is
#' deterministic across calls --- but it is not tunable via the fit's `cv_seed`.
#'
#' @param fit A fitted object from [fetwfe()]. In the fixed-p (`p < NT`) regime
#'   the SE needs either bridge selection (`q < 1`, `gls = TRUE`) or an un-whitened
#'   fit (`gls = FALSE`, any `q`, the Omega-free cluster-robust path; #312); a
#'   GLS-whitened `q >= 1` fit is rejected. The high-dimensional (`p >= NT`) path
#'   accepts any fit. [etwfe()] / [betwfe()] / [twfeCovs()] are not supported (the
#'   construction is specific to the FETWFE transformed-coefficient space).
#' @param alpha Numeric in `(0, 1)`; the confidence level is `1 - alpha`.
#'   Defaults to the `alpha` stored on the fit.
#' @param method How to form the confidence interval. `"analytic"` (default)
#'   uses the three-channel unit-clustered SE with a Gaussian critical
#'   value. `"bootstrap"` replaces the Gaussian critical value with a
#'   studentized score / influence-function **wild cluster bootstrap** (#360),
#'   **floored at the Gaussian quantile** so the interval is never narrower than
#'   the analytic Wald interval. The point estimate and the reported `se` are
#'   unchanged; only the critical value changes.
#'
#'   **This is not a few-clusters remedy.** As an *unrestricted, no-refit* score
#'   bootstrap it does not reproduce the tail inflation of the *restricted*
#'   wild-cluster bootstrap-t, and under heterogeneous cluster influence its
#'   critical value (before the floor) falls *below* the Gaussian --- so under the
#'   floor it reduces to the analytic interval exactly in the small-`N` regime; it
#'   only ever *widens* the interval when cluster influence is near-homogeneous.
#'   For a genuine few-clusters correction the restricted bootstrap-t or a CR2-type
#'   analytic adjustment is required (tracked as future work, #361). Supported for
#'   both single-sample and `indep_counts` (two-sample) fits: for a two-sample fit
#'   the cohort-weight channel is perturbed on its own independent multiplier stream
#'   over the `N` count-sample units (`sum(indep_counts) == N` is enforced), yielding
#'   the two-sample propensity variance.
#' @param B Integer; the number of wild-bootstrap replicates (default `1000`).
#'   Must be a positive integer no greater than `.Machine$integer.max`. Ignored
#'   unless `method = "bootstrap"`.
#' @param seed `NULL` (draw from the ambient RNG, the default) or a single
#'   integer within `+/- .Machine$integer.max` for a reproducible bootstrap
#'   (the RNG state is saved and restored).
#'   Ignored unless `method = "bootstrap"`.
#' @param multiplier The wild-bootstrap weight distribution: `"webb"` (default),
#'   `"rademacher"`, or `"mammen"`. `"rademacher"` (`±1`) gives a constant
#'   studentization denominator (a *percentile* bootstrap); `"webb"` and
#'   `"mammen"` vary it (a *studentized* statistic). Because the critical value is
#'   floored at the Gaussian quantile, the multiplier only affects the
#'   near-homogeneous case where the bootstrap widens above the floor; in the
#'   small-`N` / heterogeneous regime the interval is the analytic one regardless
#'   of the weight. Ignored unless `method = "bootstrap"`.
#' @param lambda_c The leading constant of the high-dimensional (`p >= NT`)
#'   nodewise penalty `lambda_node = lambda_c * max(|a|) * sqrt(log(p) / N)` (`N` =
#'   number of units). Either a single finite positive number (a fixed constant;
#'   default `1.0` = the theory scale) or the string `"cv"`, which selects the
#'   constant **per fit** by cross-validating the unit-level Riesz loss
#'   `0.5 v'Sigma v - a'v` over the KKT-feasible region (the desparsified-lasso /
#'   auto-DML standard; van de Geer; Chernozhukov-Newey-Singh), falling back to
#'   the theory scale `1.0` when no grid penalty is feasible (#295). Larger values
#'   shrink the debiasing direction more. **Unused, but still validated, when
#'   `p < NT`.** The default
#'   stays the fixed `1.0` (the theory scale); the high-dimensional coverage
#'   validated in Faletto (2025) is robust across the penalty values studied ---
#'   a cross-validated selector below the theory scale and a fixed constant above
#'   it, which bracket the default `1.0` --- so it needs no tuning for valid
#'   inference.
#' @param riesz_max_iter,riesz_tol Integer / numeric; coordinate-descent controls
#'   for the high-dimensional nodewise solver. `riesz_max_iter` must be a single
#'   positive integer no greater than `.Machine$integer.max` (default `5000L`),
#'   and `riesz_tol` must be a single finite positive number (default `1e-9`).
#'   **Unused, but still validated, when `p < NT`.**
#' @param cv_time_budget Numeric; a wall-clock backstop (in seconds) for the
#'   `lambda_c = "cv"` cross-validation. `Inf` (the default) leaves selection
#'   fully deterministic / reproducible; a finite value stops the CV early and
#'   falls back to the theory scale (`lambda_c = 1.0`) with a warning, so an
#'   adversarial high-dimensional draw cannot spin indefinitely (#384). Whether a
#'   finite budget fires depends on machine speed, so the result can too. Unused,
#'   but still validated, unless `lambda_c = "cv"` and `p >= NT`.
#'
#' @return An object of S3 class `"debiased_att"` (a named list, with a `print`
#'   and a `tidy` method) with elements:
#'   \describe{
#'     \item{att}{Numeric scalar; the debiased overall-ATT point estimate.}
#'     \item{se}{Numeric scalar; the uniformly-valid standard error,
#'       `sqrt(var_reg + var_weight + var_means)`.}
#'     \item{ci_low, ci_high}{Numeric; the `1 - alpha` interval. With
#'       `method = "analytic"` (default) this is the Wald interval
#'       `att +/- qnorm(1 - alpha/2) * se`; with `method = "bootstrap"`
#'       the critical value is the bootstrap `crit_value` (floored at
#'       `qnorm(1 - alpha/2)`, so never narrower than the Wald interval) in place
#'       of `qnorm(1 - alpha/2)`.}
#'     \item{var_reg}{Numeric; the regression (outcome) channel's contribution to
#'       `se^2`, per-unit-clustered.}
#'     \item{var_weight}{Numeric; the cohort-weight channel's contribution to
#'       `se^2` --- the fit's plug-in propensity variance (`att_var_2`), which
#'       carries the correct single- or two-sample (`indep_counts`) formula.}
#'     \item{var_means}{Numeric; the cohort-mean channel's contribution to
#'       `se^2`, from the sampling noise in the covariate means of the cohorts (0
#'       without covariates).}
#'   }
#'   `var_reg`, `var_weight` and `var_means` are the three **`se^2`-scale**
#'   (unit-scale) components, so `se = sqrt(var_reg + var_weight + var_means)`.
#'   They are *not* the paper's CLT-scale variances `V_1^full` / `V_2` /
#'   `V_3^full` from Theorem `debiased.att.thm`, which are larger by a factor on
#'   the order of `NT`.
#'
#'   For high-dimensional (`p >= NT`) fits the list additionally contains
#'   `feasibility` (`= ||Sigma v - a||_inf`, the nodewise KKT certificate, which
#'   should be `<= lambda_node`), `converged` (the coordinate-descent flag),
#'   `lambda_node` (the penalty used), `lambda_c` (the leading constant used),
#'   and `lambda_c_selection` (`"fixed"` or `"cv"`). When `lambda_c = "cv"` it
#'   also contains `lambda_cv`, the cross-validation diagnostics (the grid, the
#'   per-grid feasibility flags and CV losses, and whether the theory-scale
#'   fallback fired). These are absent for `p < NT` fits.
#'
#'   With `method = "bootstrap"` the list additionally contains
#'   `method`, `crit_value` (the studentized wild-bootstrap critical value,
#'   floored at `qnorm(1 - alpha/2)`), `B`, `multiplier`, and `alpha`. The analytic
#'   default adds none of these, so its `names()` are unchanged.
#'
#' @references
#' Faletto, G (2025). Fused Extended Two-Way Fixed Effects for
#' Difference-in-Differences with Staggered Adoptions.
#' \emph{arXiv preprint arXiv:2312.05985}.
#' \url{https://arxiv.org/abs/2312.05985}.
#' @seealso [fetwfe()] for the fused fit; [cohortTimeATTs()] / [eventStudy()] /
#'   [cohortStudy()] for the disaggregated fused effects.
#' @keywords internal
debiasedATT <- function(
	fit,
	alpha = NULL,
	method = c("analytic", "bootstrap"),
	B = 1000L,
	seed = NULL,
	multiplier = c("webb", "rademacher", "mammen"),
	lambda_c = 1.0,
	riesz_max_iter = 5000L,
	riesz_tol = 1e-9,
	cv_time_budget = Inf
) {
	method <- match.arg(method)
	multiplier <- match.arg(multiplier)
	ctx <- .validate_debiased_att_inputs(
		fit = fit,
		alpha = alpha,
		method = method,
		B = B,
		seed = seed,
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget
	)
	alpha <- ctx$alpha
	B <- ctx$B
	riesz_max_iter <- ctx$riesz_max_iter
	X <- ctx$X
	y <- ctx$y
	theta_hat <- ctx$theta_hat
	n <- ctx$n
	p <- ctx$p
	highdim <- ctx$highdim
	G <- ctx$G
	T <- ctx$T
	var_weight <- ctx$var_weight

	# Resolve actual cohort offsets (supports non-consecutive adoption).
	first_inds <- .resolve_cohort_offsets_and_first_inds(
		fit,
		G = G,
		T = T
	)$first_inds
	a_theta <- c(
		0,
		.build_att_theta_direction(fit, first_inds = first_inds, p = p)
	)

	if (abs(sum(a_theta * theta_hat) - fit$att_hat) >= 1e-6) {
		stop(
			"debiasedATT(): the ATT-direction identity failed --- the reconstructed ",
			"ATT weight does not match the fit's att_hat. The fit's fusion structure ",
			"may be unsupported. Please file an issue.",
			call. = FALSE
		)
	}

	# Fixed-p centers X (Section `sec.meth`, eqs `debiased.att.def` /
	# `debiased.ols.identity`); high-dim keeps uncentered X pending #510.
	X_dir <- if (highdim) X else scale(X, center = TRUE, scale = FALSE)
	Sig <- crossprod(X_dir) / n
	hd <- NULL
	if (!highdim) {
		v <- solve(Sig + (1e-6 * mean(diag(Sig))) * diag(p), a_theta[-1])
		theta_nuis <- theta_hat
	} else {
		# Nodewise penalty uses N = n / T clusters (not NT).
		hd <- .debiased_att_highdim_direction(
			X = X,
			y = y,
			Sig = Sig,
			a_th = a_theta[-1],
			N_units = n / T,
			T = T,
			p = p,
			lambda_c = lambda_c,
			riesz_max_iter = riesz_max_iter,
			riesz_tol = riesz_tol,
			cv_time_budget = cv_time_budget
		)
		v <- hd$v
		theta_nuis <- hd$theta_nuis
	}
	# `resid` is already centered because `theta_nuis[1]` is
	# `mean(y) - colMeans(X)' theta_nuis[-1]`.
	resid <- as.numeric(y - theta_nuis[1] - X %*% theta_nuis[-1])
	score <- as.numeric((X_dir %*% v) * resid)
	att_db <- sum(a_theta * theta_nuis) + mean(score)

	unit <- rep(seq_len(n / T), each = T)
	unit_scores <- tapply(score, unit, sum)
	var_reg <- sum(unit_scores^2) / n^2

	# Third term of Eq. `debiased.att.se`, with divisor `N_g - 1` in place of
	# `N_g` in each cohort's covariance (see `.cohort_mean_if()`).
	beta_nuis <- untransformCoefImproved(
		theta_nuis[-1],
		first_inds = first_inds,
		T = T,
		G = G,
		p = p,
		d = fit$d,
		num_treats = length(fit$treat_inds),
		fusion_structure = fit$fusion_structure,
		d_inv_treat = fit$internal$d_inv_treat
	)
	a_cells <- .build_att_beta_direction(
		first_inds = first_inds,
		num_treats = length(fit$treat_inds),
		G = G,
		p = p,
		treat_inds = fit$treat_inds,
		cohort_probs = fit$cohort_probs
	)[fit$treat_inds]
	mean_scores <- n *
		as.numeric(.cohort_mean_if(
			X_ints = fit$internal$X_ints,
			beta_int = beta_nuis[fit$treat_int_inds],
			treat_int_inds = fit$treat_int_inds,
			omega = matrix(a_cells),
			N = n / T,
			T = T,
			G = G
		))
	var_means <- sum(mean_scores^2) / n^2

	se_db <- sqrt(var_reg + var_weight + var_means)
	ci <- .att_wald_ci(att_db, se_db, alpha)
	out <- list(
		att = att_db,
		se = se_db,
		ci_low = ci[1L],
		ci_high = ci[2L],
		var_reg = var_reg,
		var_weight = var_weight,
		var_means = var_means
	)
	if (highdim) {
		out <- .attach_highdim_diagnostics(
			out = out,
			feasibility = hd$feasibility,
			converged = hd$converged,
			lambda_node = hd$lambda_node,
			lambda_c = lambda_c,
			lambda_c_used = hd$lambda_c_used,
			lambda_cv = hd$lambda_cv
		)
	}
	# Analytic default adds none of these fields (preserves its `names()`
	# contract).
	if (method == "bootstrap") {
		boot <- .debiased_att_wild_boot(
			fit = fit,
			psi1 = unit_scores,
			var_reg = var_reg,
			var_weight = var_weight,
			psi3 = if (length(fit$treat_int_inds) > 0L) mean_scores,
			var_means = var_means,
			att = att_db,
			alpha = alpha,
			n = n,
			G = G,
			T = T,
			B = B,
			seed = seed,
			multiplier = multiplier
		)
		out$ci_low <- boot$ci_low
		out$ci_high <- boot$ci_high
		out$method <- "bootstrap"
		out$crit_value <- boot$crit
		out$B <- B
		out$multiplier <- multiplier
		out$alpha <- alpha
	}
	class(out) <- "debiased_att"
	out
}

#' @title Validate inputs and extract panel context for `debiasedATT()`
#' @description Checks the fit class, confidence level, optional wild-bootstrap
#'   controls, high-dimensional nodewise controls, fixed-`p` GLS `calc_ses`
#'   precondition, `add_ridge` incompatibility, cohort-weight variance `V2`,
#'   and balanced-panel row count in their canonical order.
#' @inheritParams debiasedATT
#' @return Named list with `alpha`, `B`, `riesz_max_iter`, `X`, `y`,
#'   `theta_hat`, `n`, `p`, `highdim`, `G`, `T`, and `var_weight`.
#' @keywords internal
#' @noRd
.validate_debiased_att_inputs <- function(
	fit,
	alpha,
	method,
	B,
	seed,
	lambda_c,
	riesz_max_iter,
	riesz_tol,
	cv_time_budget
) {
	if (!inherits(fit, "fetwfe")) {
		stop(
			"debiasedATT() requires a fitted object from fetwfe(). The debiased ",
			"ATT construction is specific to FETWFE's transformed-coefficient ",
			"space and is not defined for etwfe()/betwfe()/twfeCovs(). Got class: ",
			paste(class(fit), collapse = ", "),
			".",
			call. = FALSE
		)
	}

	if (is.null(alpha)) {
		alpha <- fit$alpha
	}
	.validate_alpha_arg(alpha, "debiasedATT")

	if (method == "bootstrap") {
		B <- .validate_boot_args(B, seed, "debiasedATT")
	}

	riesz_max_iter <- .validate_highdim_nodewise_args(
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget,
		fn_name = "debiasedATT"
	)

	X <- fit$internal$X_final
	y <- as.numeric(fit$internal$y_final)
	theta_hat <- fit$internal$theta_hat
	n <- nrow(X)
	p <- ncol(X)
	highdim <- p >= n

	# Only a GLS-whitened (`!is.na(sig_eps_sq)`) fixed-p fit with
	# `calc_ses = FALSE` lacks a validated debiased SE: `gls = FALSE` (`sig_eps_sq`
	# is NA) uses the Omega-free cluster-robust sandwich for any q, and high-dim
	# refits its own q = 1 nuisance. `is.na(sig_eps_sq)` is an exact proxy for
	# `gls = FALSE` (REML estimates it under `gls = TRUE` even when q >= 1).
	if (!highdim && !isTRUE(fit$internal$calc_ses) && !is.na(fit$sig_eps_sq)) {
		stop(
			"debiasedATT() requires a fit computed with q < 1 (bridge selection) in ",
			"the fixed-p (p < NT) regime when the design is GLS-whitened ",
			"(`gls = TRUE`), so a valid debiased standard error exists. This fit has ",
			"calc_ses = FALSE, either because q >= 1 (no bridge-selection SE is ",
			"available) or because a q < 1 fit's selected-support Gram was singular. ",
			"Re-fit with q < 1 (e.g. q = 0.5) on a well-conditioned support, or with ",
			"`gls = FALSE` for the cluster-robust SE.",
			call. = FALSE
		)
	}

	# `add_ridge = TRUE` augments `y_final` to length NT + p against unaugmented
	# `X_final` (NT rows) and un-shrinks post-fit; reject cleanly.
	if (length(y) != n) {
		stop(
			"debiasedATT() does not support fits made with add_ridge = TRUE ",
			"(the ridge-augmented design and post-fit un-shrink are outside the ",
			"validated debiased construction). Re-fit with add_ridge = FALSE.",
			call. = FALSE
		)
	}

	G <- fit$G
	T <- fit$T

	# Prefer stored `att_var_2` (preserves two-sample `indep_counts` formula);
	# recompute via `.plugin_v2()` when absent (`calc_ses = FALSE`).
	att_var_2 <- fit$internal$variance_components$att_var_2
	var_weight <- if (
		is.null(att_var_2) ||
			!is.numeric(att_var_2) ||
			length(att_var_2) != 1L ||
			is.na(att_var_2)
	) {
		.plugin_v2(fit)
	} else {
		att_var_2
	}

	if (n %% T != 0L) {
		stop(
			"debiasedATT(): internal design has ",
			n,
			" rows, not a multiple of T = ",
			T,
			" (expected a balanced panel). Please file an issue.",
			call. = FALSE
		)
	}

	list(
		alpha = alpha,
		B = if (method == "bootstrap") B,
		riesz_max_iter = riesz_max_iter,
		X = X,
		y = y,
		theta_hat = theta_hat,
		n = n,
		p = p,
		highdim = highdim,
		G = G,
		T = T,
		var_weight = var_weight
	)
}

#' @title High-dimensional nodewise direction and `q = 1` nuisance for `debiasedATT()`
#' @description Resolves `lambda_c` via `.resolve_highdim_lambda_c()`, solves
#'   the nodewise debiasing direction via `.solve_nodewise()`, emits
#'   feasibility/convergence warnings, and fits the internal `q = 1` nuisance
#'   via `.fit_q1_nuisance()`.
#' @inheritParams debiasedATT
#' @param X Numeric `n x p` design matrix.
#' @param y Numeric length-`n` response vector.
#' @param Sig Numeric `p x p` Gram matrix `crossprod(X) / n`.
#' @param a_th Numeric length-`p` theta-space ATT direction (no intercept).
#' @param N_units,T,p Integers; unit count (`n / T`), periods, and columns.
#' @return Named list with `v`, `theta_nuis`, `feasibility`, `converged`,
#'   `lambda_node`, `lambda_c_used`, and `lambda_cv`.
#' @keywords internal
#' @noRd
.debiased_att_highdim_direction <- function(
	X,
	y,
	Sig,
	a_th,
	N_units,
	T,
	p,
	lambda_c,
	riesz_max_iter,
	riesz_tol,
	cv_time_budget
) {
	lc <- .resolve_highdim_lambda_c(
		Sig = Sig,
		a_att = a_th,
		X = X,
		N = N_units,
		T = T,
		lambda_c = lambda_c,
		riesz_max_iter = riesz_max_iter,
		riesz_tol = riesz_tol,
		cv_time_budget = cv_time_budget
	)
	lambda_c_used <- lc$lambda_c_used
	lambda_cv <- lc$lambda_cv
	nodewise <- .solve_nodewise(
		Sig,
		a_th,
		p = p,
		N = N_units,
		lambda_c = lambda_c_used,
		max_iter = riesz_max_iter,
		tol = riesz_tol
	)
	v <- nodewise$v
	lambda_node <- nodewise$lambda_node
	feasibility <- nodewise$feasibility
	converged <- nodewise$converged
	if (!.riesz_feasible(feasibility, lambda_node)) {
		warning(
			"debiasedATT(): the high-dimensional nodewise direction did not meet ",
			"its feasibility constraint (||Sig v - a||_inf = ",
			signif(feasibility, 3),
			" > lambda_node = ",
			signif(lambda_node, 3),
			"); the standard error may be unreliable. Raise `riesz_max_iter` ",
			"and/or `lambda_c`.",
			call. = FALSE
		)
	} else if (!converged) {
		warning(
			"debiasedATT(): the high-dimensional nodewise solver hit ",
			"`riesz_max_iter` (the feasibility constraint is met, but more ",
			"iterations would tighten the direction).",
			call. = FALSE
		)
	}
	# Internal q = 1 fused lasso: its l1 rate controls the high-dim
	# orthogonalization remainder (q < 1 bridge is non-uniform).
	theta_nuis <- .fit_q1_nuisance(X, y, N_units, T)
	list(
		v = v,
		theta_nuis = theta_nuis,
		feasibility = feasibility,
		converged = converged,
		lambda_node = lambda_node,
		lambda_c_used = lambda_c_used,
		lambda_cv = lambda_cv
	)
}

#' @title Studentized wild cluster bootstrap for the debiased overall ATT
#' @description Computes the `(1 - alpha)` critical value for [debiasedATT()]'s
#'   CI without refitting, perturbing the regression (`psi1`), cohort-weight
#'   (`psi2`, built via `.build_propensity_if()` from the bridge `catt`/`att_hat`)
#'   and cohort-mean (`psi3`) channels with independent multipliers and flooring
#'   `crit` at `qnorm(1 - alpha/2)`.
#' @param fit A `"fetwfe"` fit.
#' @param psi1 Numeric length-N per-unit V1 regression influence summands.
#' @param psi3 Numeric length-N per-unit V3 cohort-mean influence summands, or
#'   `NULL` without covariates.
#' @param var_reg,var_weight,var_means Numeric scalars; analytic V1/V2/V3
#'   variance components.
#' @param att Numeric scalar; debiased overall-ATT estimate.
#' @param alpha Numeric in `(0, 1)`.
#' @param n,G,T,B Integers; observations `N * T`, treated cohorts, periods,
#'   replicates.
#' @param seed `NULL` (ambient RNG) or integer passed to
#'   `.with_preserved_rng()`.
#' @param multiplier Weight type passed to `.draw_multipliers()`.
#' @return A list with `crit`, `ci_low`, `ci_high`.
#' @keywords internal
#' @noRd
.debiased_att_wild_boot <- function(
	fit,
	psi1,
	var_reg,
	var_weight,
	psi3,
	var_means,
	att,
	alpha,
	n,
	G,
	T,
	B,
	seed,
	multiplier
) {
	N <- length(psi1)
	se <- sqrt(var_reg + var_weight + var_means)
	# Bridge `catt`/`att_hat` matches `.plugin_v2()`, so
	# `sum(psi2^2) / n^2 == var_weight`.
	cohort_probs_overall <- fit$cohort_probs_overall
	S <- sum(cohort_probs_overall[seq_len(G)])
	a_att_G <- (fit$catt_df$estimate - fit$att_hat) / S
	psi2 <- as.numeric(.build_propensity_if(
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		N = N,
		T = T,
		A = matrix(a_att_G, nrow = G, ncol = 1L),
		caller = "debiasedATT()"
	))
	if (
		abs(sum(psi2^2) / n^2 - var_weight) > 1e-6 * max(1, abs(var_weight)) ||
			abs(sum(psi3^2) / n^2 - var_means) > 1e-6 * max(1, abs(var_means))
	) {
		stop(
			"debiasedATT(): internal wild-bootstrap V2/V3 influence-function ",
			"anchor failed (the per-unit cohort-weight or cohort-mean IF does ",
			"not reproduce `var_weight` / `var_means`). This should not happen ",
			"for a supported fit; please report it.",
			call. = FALSE
		)
	}
	if (!is.finite(se) || se <= 0) {
		# Report the floored crit to match `@return`; CI is [att, att].
		return(list(
			crit = stats::qnorm(1 - alpha / 2),
			ci_low = att,
			ci_high = att
		))
	}
	psi2 <- c(psi2, psi3)
	# INVARIANT: `xi` and `eta` MUST stay independent. Both parts of `psi2`
	# depend on the cohorts and covariates only, so they are uncorrelated with
	# the regression channel `psi1`.
	draw_boot <- function() {
		xi <- .draw_multipliers(N, B, multiplier)
		eta <- .draw_multipliers(length(psi2), B, multiplier)
		num <- crossprod(psi1, xi) + crossprod(psi2, eta)
		den <- sqrt(crossprod(psi1^2, xi^2) + crossprod(psi2^2, eta^2))
		as.numeric(num / den)
	}
	t_boot <- if (is.null(seed)) {
		draw_boot()
	} else {
		.with_preserved_rng(seed, draw_boot())
	}
	crit <- as.numeric(stats::quantile(
		abs(t_boot),
		probs = 1 - alpha,
		names = FALSE
	))
	# Floor at the Gaussian quantile: the unrestricted score wild bootstrap
	# self-normalizes and can fall below `qnorm(1 - alpha / 2)` under
	# heterogeneous cluster influence (MacKinnon-Webb).
	crit <- max(crit, stats::qnorm(1 - alpha / 2))
	list(crit = crit, ci_low = att - crit * se, ci_high = att + crit * se)
}

#' @title Print a debiased overall-ATT estimate
#' @description Compact display of [debiasedATT()]'s estimate, standard error, and
#'   Wald confidence interval. In the high-dimensional (`p >= NT`) regime it also
#'   surfaces the nodewise-direction diagnostics
#'   (`lambda_c` / `lambda_node`, KKT feasibility, convergence) the documentation
#'   tells users to inspect; the fixed-`p` print shows only the estimate block.
#' @param x A `"debiased_att"` object from [debiasedATT()].
#' @param ... Ignored.
#' @return `x`, invisibly.
#' @keywords internal
#' @export
print.debiased_att <- function(x, ...) {
	highdim <- !is.null(x$lambda_node)
	boot <- identical(x$method, "bootstrap")
	cat(sprintf(
		"Debiased overall ATT (%s regime)\n",
		if (highdim) "high-dimensional" else "fixed-p"
	))
	# Bootstrap `crit` is non-Gaussian, so read level from `alpha` instead of
	# inverting `pnorm`.
	level <- if (boot) {
		round(100 * (1 - x$alpha))
	} else if (is.finite(x$se) && x$se > 0) {
		round(100 * (2 * stats::pnorm((x$ci_high - x$att) / x$se) - 1))
	} else {
		NA_real_
	}
	ci_label <- if (is.na(level)) "Wald CI" else sprintf("%g%% CI", level)
	cat(sprintf("  Estimate:   %.4f\n", x$att))
	# Always cluster-robust (no se_type selector); kept unqualified (#446).
	cat(sprintf("  Std. Error: %.4f\n", x$se))
	cat(sprintf("  %s: [%.4f, %.4f]\n", ci_label, x$ci_low, x$ci_high))
	if (boot) {
		cat(sprintf(
			"  CI method:  wild cluster bootstrap (B = %d, %s weights; crit = %.3f)\n",
			x$B,
			x$multiplier,
			x$crit_value
		))
	}
	if (highdim) {
		.print_highdim_diagnostics(x)
	}
	invisible(x)
}

#' @title Tidy a debiased overall-ATT estimate
#' @description One-row `broom::tidy()` data frame for a [debiasedATT()] result,
#'   following the package's `broom` column convention (`term`, `estimate`,
#'   `std.error`, `conf.low`, `conf.high`) -- the same columns `tidy.fetwfe()` /
#'   `tidy.eventStudy()` return.
#' @param x A `"debiased_att"` object from [debiasedATT()].
#' @param ... Ignored.
#' @return A one-row data frame with columns `term`, `estimate`, `std.error`,
#'   `conf.low`, `conf.high`.
#' @importFrom generics tidy
#' @keywords internal
#' @export
tidy.debiased_att <- function(x, ...) {
	data.frame(
		term = "overall ATT",
		estimate = x$att,
		std.error = x$se,
		conf.low = x$ci_low,
		conf.high = x$ci_high,
		stringsAsFactors = FALSE
	)
}

#' Run debiasedATT() on simulated data
#'
#' @description
#' Convenience wrapper mirroring the `*WithSimulatedData()` pattern: fits
#' [fetwfe()] on a `"FETWFE_simulated"` object (via [fetwfeWithSimulatedData()])
#' and returns [debiasedATT()] on the fit.
#'
#' @param simulated_obj An object of class `"FETWFE_simulated"` (from
#'   [simulateData()]).
#' @param q Numeric; the `L_q` bridge penalty exponent. Must be `< 1` (the
#'   debiased SE requires bridge selection). Defaults to `0.5`.
#' @param alpha Numeric in `(0, 1)` or `NULL`; confidence level `1 - alpha`.
#'   Default `NULL`, inheriting the `alpha` stored on the fit.
#' @param ... Further arguments forwarded to [fetwfeWithSimulatedData()] (e.g.
#'   `fusion_structure`, `lambda_selection`, `cv_seed`).
#' @return An object of class `"debiased_att"` (see [debiasedATT()]).
#' @seealso [debiasedATT()], [fetwfeWithSimulatedData()].
#' @keywords internal
debiasedATTWithSimulatedData <- function(
	simulated_obj,
	q = 0.5,
	alpha = NULL,
	...
) {
	fit <- fetwfeWithSimulatedData(simulated_obj, q = q, ...)
	debiasedATT(fit, alpha = alpha)
}
