#' @title Combine the ATT variance pieces into the headline variance
#' @description Returns the tight Gaussian sum `att_var_1 + att_var_2`
#'   (independent-sample case, or same-data (Psi-IF) case under
#'   `se_type != "conservative"`) or the Cauchy-Schwarz upper bound
#'   `att_var_1 + att_var_2 + 2 * sqrt(att_var_1 * att_var_2)` (same-data
#'   non-(Psi-IF) case via `se_type = "conservative"`). Returns a VARIANCE;
#'   callers apply `sqrt()` for a standard error. Theorem 6.4(c') / (c),
#'   Assumption (Psi-IF).
#' @param att_var_1,att_var_2 Numeric; the variance from the regression
#'   coefficients and the cohort covariate means (`att_var_1 + att_var_3` in the
#'   fitted object) and the cohort-probability variance (applied elementwise).
#' @param indep Logical; `TRUE` in the independent-sample case (each caller's
#'   local flag: `indep_probs` / `indep_counts_used` / `is_indep`).
#' @param se_type Character; the fit's `se_type`.
#' @return Numeric; the combined variance. Apply `sqrt()` for a standard error.
#' @keywords internal
#' @noRd
.combine_att_variance <- function(att_var_1, att_var_2, indep, se_type) {
	if (indep || !identical(se_type, "conservative")) {
		att_var_1 + att_var_2
	} else {
		att_var_1 + att_var_2 + 2 * sqrt(att_var_1 * att_var_2)
	}
}

#' @title Calculate Overall ATT and its Standard Error for ETWFE
#' @description Computes the overall Average Treatment Effect on the Treated
#'   (ATT) by taking a weighted average of cohort-specific ATTs. It also
#'   calculates the standard error for this overall ATT, potentially considering
#'   variability from estimated cohort probabilities.
#' @param sig_eps_sq Numeric scalar; variance of the idiosyncratic error term.
#' @param N Integer; total number of units.
#' @param T Integer; total number of time periods.
#' @param G Integer; total number of treated cohorts.
#' @param num_treats Integer; total number of base treatment effect parameters.
#' @param cohort_tes Numeric vector; estimated ATTs for each of the `G` cohorts.
#' (Simple average of all of the estimated treatment effects for each cohort
#' across time.)
#' @param cohort_probs Numeric vector; weights for each cohort, typically
#'   estimated probabilities of belonging to cohort `g` conditional on being
#'   treated. Length `G`. Sums to 1.
#' @param psi_mat Numeric matrix; matrix where column `g` is `psi_g` (from
#'   `getCohortATTsFinal`). Dimensions: `length(sel_treat_inds_shifted)` x `G`.
#' @param gram_inv Numeric matrix; inverse of the Gram matrix for selected
#'   treatment effect features.
#' @param tes Numeric vector; all `num_treats` estimated treatment effects
#'   (original parameterization).
#' @param cohort_probs_overall Numeric vector; estimated marginal probabilities
#'   of belonging to each treated cohort P(W=g). Length `G`.
#' @param calc_ses Logical; if `TRUE`, calculate standard errors.
#' @param indep_probs Logical; if `TRUE`, assumes `cohort_probs` (and
#'   `cohort_probs_overall`) were estimated from an independent sample, leading
#'   to the asymptotically-exact two-sample SE formula `sqrt(att_var_1 +
#'   att_var_2 + att_var_3)`. When `FALSE`, the same-data SE combination is
#'   governed by `se_type`: `"default"` returns the same tight Gaussian SE, from
#'   Theorem (c$'$) under (Psi-IF); `"conservative"` returns
#'   the Cauchy-Schwarz upper bound from part (c).
#' @param se_type Character; one of `"default"` (tight Gaussian variance under
#'   (Psi-IF), Theorem (c$'$)), `"conservative"` (Cauchy-Schwarz upper bound
#'   from Theorem (c) for non-(Psi-IF) propensity estimators), or `"cluster"`
#'   (experimental unit-clustered Liang-Zeger sandwich SE; overrides the
#'   model-based `V_1` only, still uses the tight combination).
#'   Default `"default"`.
#' @param sandwich_full Numeric matrix (or `NULL`); the full cluster-robust
#'   sandwich variance on the selected support, as returned by
#'   `getCohortATTsFinal()`. Required when `se_type = "cluster"` and
#'   `calc_ses = TRUE`.
#' @param treat_block_mask Logical vector (or `NULL`) of length
#'   `nrow(sandwich_full)`, marking which columns correspond to treatment-effect
#'   features. Required when `se_type = "cluster"` and `calc_ses = TRUE`.
#' @param mean_if Numeric matrix from `.treat_coef_mean_if()`, or `NULL` when
#'   standard errors are not computed or omitted.
#' @return A list containing:
#'   \item{att_hat}{Numeric scalar; the estimated overall ATT.}
#'   \item{att_te_se}{Numeric scalar; the standard error for `att_hat`. NA if
#'     `calc_ses` is `FALSE`.}
#'   \item{att_te_se_no_prob}{Numeric scalar; standard error for `att_hat`
#'     ignoring variability from estimating cohort probabilities (i.e.,
#'     `sqrt(att_var_1 + att_var_3)`). NA if `calc_ses` is `FALSE`.}
#'   \item{att_var_1}{Numeric scalar; the Kock-2013 regression-coefficient
#'     variance contribution. Maps to paper's `V_1 := sigma^2 * alpha' * Sigma^{-1} * alpha`
#'     up to `Var(hat_T_N) approx V_1 / N` (so `V_1 = N * att_var_1` at the
#'     per-unit scale paper notation uses). NA if `calc_ses` is `FALSE`.}
#'   \item{att_var_2}{Numeric scalar; the propensity-score variance
#'     contribution. Maps to paper's `V_2 := v_psi(beta_0, S)` analogously.
#'     NA if `calc_ses` is `FALSE`.}
#'   \item{att_var_3}{Numeric scalar; the contribution of the estimated cohort
#'     covariate means. Maps to paper's `V_3 := v_mu(alpha)` analogously. NA if
#'     `calc_ses` is `FALSE`.}
#' @details Combines `att_var_1` (`.compute_att_var1()`), `att_var_2`
#'   (`getSecondVarTermOLS()`) and `att_var_3` (`.cohort_mean_var()`) via
#'   `.combine_att_variance()`: tight Gaussian
#'   sum when `indep_probs = TRUE` or when `indep_probs = FALSE` with
#'   `se_type != "conservative"` (Theorem `te.asym.norm.thm`(c$'$) for the cohort
#'   sample proportions),
#'   and Theorem (c) Cauchy-Schwarz bound under `se_type = "conservative"` with
#'   `indep_probs = FALSE`.
#' @keywords internal
#' @noRd
getTeResultsOLS <- function(
	sig_eps_sq,
	N,
	T,
	G,
	num_treats,
	cohort_tes,
	cohort_probs,
	psi_mat,
	gram_inv,
	tes,
	cohort_probs_overall,
	calc_ses,
	indep_probs = FALSE,
	se_type = "default",
	sandwich_full = NULL,
	treat_block_mask = NULL,
	mean_if = NULL
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)

	att_hat <- as.numeric(cohort_tes %*% cohort_probs)

	if (calc_ses) {
		stopifnot(nrow(psi_mat) == length(tes))
		stopifnot(nrow(psi_mat) <= num_treats)
		stopifnot(ncol(psi_mat) == G)

		att_var_1 <- .compute_att_var1(
			psi_mat = psi_mat,
			cohort_probs = cohort_probs,
			se_type = se_type,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask,
			sig_eps_sq = sig_eps_sq,
			gram_inv = gram_inv,
			N = N,
			T = T,
			label = "getTeResultsOLS/att_var_1"
		)

		stopifnot(length(tes) <= num_treats)
		stopifnot(length(tes) == nrow(psi_mat))

		# Second variance term: convergence of cohort membership probabilities
		att_var_2 <- getSecondVarTermOLS(
			psi_mat = psi_mat,
			tes = tes,
			cohort_probs_overall = cohort_probs_overall,
			num_treats = num_treats,
			N = N,
			T = T,
			G = G
		)
		att_var_3 <- .cohort_mean_var(mean_if, psi_mat %*% cohort_probs)
	} else {
		att_var_1 <- NA_real_
		att_var_2 <- NA_real_
		att_var_3 <- NA_real_
	}

	return(.assemble_te_results(
		att_hat = att_hat,
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		att_var_3 = att_var_3,
		indep_probs = indep_probs,
		se_type = se_type,
		calc_ses = calc_ses
	))
}

#' @title Calculate Second Variance Term for ATT Standard Error for ETWFE
#' @description Computes the second component of the variance for the Average
#'   Treatment Effect on the Treated (ATT). This component accounts for the
#'   variability due to the estimation of cohort membership probabilities.
#' @param psi_mat Numeric matrix; a matrix where each column `g` is the `psi_g`
#'   vector used in calculating the ATT for cohort `g`. Dimensions:
#'   `length(sel_treat_inds_shifted)` x `G`.
#' @param tes Numeric vector; the estimated treatment effects for all
#'   `num_treats` possible cohort-time combinations.
#' @param cohort_probs_overall Numeric vector; estimated marginal probabilities
#'   of belonging to each treated cohort (P(W=g)). Length `G`.
#' @param num_treats Integer; total number of base treatment effect parameters.
#' @param N Integer; total number of units.
#' @param T Integer; total number of time periods.
#' @param G Integer; total number of treated cohorts.
#' @return A numeric scalar representing the second variance component for the
#'   ATT.
#' @keywords internal
#' @noRd
getSecondVarTermOLS <- function(
	psi_mat,
	tes,
	cohort_probs_overall,
	num_treats,
	N,
	T,
	G
) {
	stopifnot(length(tes) == nrow(psi_mat))
	# Multinomial covariance matrix for the sample cohort proportions.
	Sigma_pi_hat <- .multinomial_cov(cohort_probs_overall[1:G])

	stopifnot(nrow(Sigma_pi_hat) == G)
	stopifnot(ncol(Sigma_pi_hat) == G)

	# Jacobian for mapping cohort probabilities to ATT proportions: see the
	# Proof of Theorem 6.1 (Consistency of FETWFE), paper label `main.te.cons.thm`.
	jacobian_mat <- .build_jacobian(
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		d_inv_treat_sel = NULL,
		mode = "scalar_block_avg"
	)

	stopifnot(nrow(psi_mat) <= num_treats)
	stopifnot(ncol(psi_mat) == G)

	stopifnot(length(tes) == nrow(psi_mat))

	# Estimated-propensity variance term: Theorem 6.4(b) (Asymptotic Confidence
	# Intervals for FETWFE), eq. `v.n.r.t.att.rand`.
	#
	# Issue #127: `Sigma_pi_hat` quadratic form is PSD in exact arithmetic, so
	# `att_var_2 >= 0` always -- but floating-point cancellation can leave a
	# near-zero value marginally negative, NaN-ing the conservative
	# overall-ATT-SE branch `2 * sqrt(att_var_1 * att_var_2)` downstream.
	# `remedy = NULL` because this site is not on the simultaneous-band path.
	att_var_2 <- .floor_cohort_prob_var(
		T *
			as.numeric(
				t(tes) %*%
					psi_mat %*%
					t(jacobian_mat) %*%
					Sigma_pi_hat %*%
					jacobian_mat %*%
					t(psi_mat) %*%
					tes
			) /
			(N * T),
		"getSecondVarTermOLS/att_var_2",
		remedy = NULL
	)

	return(att_var_2)
}


# getPsiGUnfused
#' @title Calculate Psi Vector for Cohort ATT (Unfused Case)
#' @description Computes the `psi_g` vector for a specific cohort `g` when no
#'   fusion penalization is applied to the treatment effects (or when calculating
#'   SEs as if it were an OLS on selected variables). This vector is used in
#'   standard error calculations for the cohort's Average Treatment Effect on
#'   the Treated (ATT). Specifically, `psi_g` places the constant
#'   `1 / k_full` (where `k_full = last_ind_g - first_ind_g + 1` is the
#'   cohort's full treatment-block size) at each position corresponding to a
#'   selected treatment effect in cohort `g`, and zero elsewhere --- so that
#'   `t(psi_g) %*% theta_hat_treat_sel == cohort_tes[g]`.
#' @param first_ind_g Integer; the index of the first treatment effect for
#'   cohort `g` within the `num_treats` block of treatment effects.
#' @param last_ind_g Integer; the index of the last treatment effect for
#'   cohort `g` within the `num_treats` block.
#' @param sel_treat_inds_shifted Integer vector; indices of all selected
#'   treatment effects within the `num_treats` block, shifted to start from 1.
#' @return A numeric vector `psi_g` of length
#'   `length(sel_treat_inds_shifted)`. Positions corresponding to selected
#'   treatment effects in cohort `g` carry `1 / k_full`; other positions are
#'   zero. Returns a zero vector if no coefficients in cohort `g`'s block are
#'   selected.
#' @details Divides by the full cohort block size `k_full` (rather than the
#'   selected count `k_sel`) so that
#'   `t(psi_g) %*% theta_hat_treat_sel == cohort_tes[g]`, since
#'   `cohort_tes[g] = mean(tes[first_ind_g:last_ind_g])` averages over the full
#'   block (unselected entries are exact zeros post-bridge).
#' @keywords internal
#' @noRd
getPsiGUnfused <- function(
	first_ind_g,
	last_ind_g,
	sel_treat_inds_shifted
) {
	k_full <- last_ind_g - first_ind_g + 1
	stopifnot(k_full >= 1)

	which_inds_ir <- sel_treat_inds_shifted %in% (first_ind_g:last_ind_g)

	psi_g <- rep(0, length(sel_treat_inds_shifted))

	if (sum(which_inds_ir) > 0) {
		inds_g <- which(which_inds_ir)

		stopifnot(is.integer(inds_g) | is.numeric(inds_g))
		stopifnot(identical(inds_g, as.integer(round(inds_g))))
		stopifnot(length(inds_g) >= 1)
		stopifnot(length(inds_g) == length(unique(inds_g)))
		stopifnot(length(inds_g) <= length(sel_treat_inds_shifted))
		stopifnot(all(inds_g %in% 1:length(sel_treat_inds_shifted)))

		psi_g[inds_g] <- 1 / k_full
	}

	return(psi_g)
}


#' @title Compute the unit-clustered sandwich variance on the selected support
#' @description Internal helper used when `se_type = "cluster"`. Computes the
#'   full Liang-Zeger CR1 sandwich variance matrix
#'   `(X_S' X_S)^{-1} %*% sum_i X_{i.S}' eps_i eps_i' X_{i.S} %*% (X_S' X_S)^{-1}`
#'   with units `i = 1, ..., N` as clusters and an `N/(N-1)` cluster-count
#'   adjustment (matching `sandwich::vcovCL(cadjust = TRUE, type = "HC0")`).
#'   The design `X_S` is internally centered and scaled (consistent with how
#'   `getGramInv` computes the bread), and the scales cancel in the result. The
#'   residuals must come from OLS on the selected support, not bridge residuals;
#'   the two differ in finite samples and only the OLS residuals are justified
#'   under the oracle-property argument.
#' @param X_S Numeric matrix, NT-by-p_S; the design matrix restricted to the
#'   selected support, in the coordinate system the regression was solved in
#'   (GLS-transformed for ETWFE/twfeCovs/BETWFE in beta-space;
#'   fusion-then-GLS-transformed for FETWFE in theta-space).
#' @param residuals Numeric vector of length NT; residuals from OLS on the
#'   selected support.
#' @param N Integer; number of units.
#' @param T Integer; number of time periods (panel is balanced).
#' @param on_singular `"stop"` (default) errors with `.SINGULAR_GRAM_NO_SE_MSG`
#'   when the centered Gram is singular; `"degrade"` warns with
#'   `.SINGULAR_GRAM_NO_SE_MSG` and returns `NULL`.
#' @return A p_S-by-p_S symmetric matrix giving the cluster-robust sandwich
#'   variance on the selected support, or `NULL` when `on_singular = "degrade"`
#'   and the centered Gram is singular.
#' @references
#' Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
#'   generalized linear models. *Biometrika* 73(1), 13-22.
#' Bertrand, M., Duflo, E., & Mullainathan, S. (2004). How much should we
#'   trust differences-in-differences estimates? *Quarterly Journal of
#'   Economics* 119(1), 249-275.
#' @keywords internal
#' @noRd
.compute_cluster_robust_sandwich <- function(
	X_S,
	residuals,
	N,
	T,
	on_singular = c("stop", "degrade")
) {
	on_singular <- match.arg(on_singular)
	stopifnot(nrow(X_S) == N * T)
	stopifnot(length(residuals) == N * T)
	X_S_scaled <- my_scale(X_S)
	col_scales <- attr(X_S_scaled, "scaled:scale")
	# Convert LAPACK rank-deficiency error into `.SINGULAR_GRAM_NO_SE_MSG`
	# (shared with `getGramInv()` in `R/gls_machinery.R`).
	gram_inv_full <- tryCatch(
		solve(crossprod(X_S_scaled)),
		error = function(e) NULL
	)
	if (is.null(gram_inv_full)) {
		if (identical(on_singular, "degrade")) {
			warning(.SINGULAR_GRAM_NO_SE_MSG)
			return(NULL)
		}
		stop(.SINGULAR_GRAM_NO_SE_MSG, call. = FALSE)
	}
	# Vectorized cluster meat: `sum_i (X_i' eps_i)(X_i' eps_i)' = crossprod(XEps)`
	# with per-unit row sums via `rowsum()`.
	weighted <- X_S_scaled * residuals
	unit_id <- rep(seq_len(N), each = T)
	XEps <- rowsum(weighted, group = unit_id, reorder = FALSE)
	meat <- crossprod(XEps)
	cadjust <- N / (N - 1)
	cadjust *
		gram_inv_full %*% meat %*% gram_inv_full /
		tcrossprod(col_scales)
}

#' @title Assemble the cluster-robust sandwich for the OLS-selected support
#' @description
#' Wraps the cluster-sandwich assembly (called via
#' `.recompute_gram_and_sandwich()`): extracts `X_S` from `X_final`, fits OLS
#' on `(1, X_S)`, computes `.compute_cluster_robust_sandwich()`, and builds
#' `treat_block_mask`.
#' @param X_final Numeric matrix. The post-GLS, post-augmentation design.
#' @param y_final Numeric vector. The post-GLS response (length >= `N * T`;
#'   only the first `N * T` entries are used).
#' @param N Integer. Number of units.
#' @param T Integer. Number of time periods.
#' @param treat_inds Integer vector. 1-based indices of treatment features in
#'   `X_final`.
#' @param sel_feat_inds Integer vector or `NULL` (default: use all columns of
#'   `X_final`).
#' @param on_singular `"stop"` (default) errors with `.SINGULAR_GRAM_NO_SE_MSG`
#'   when the centered Gram is singular; `"degrade"` warns with
#'   `.SINGULAR_GRAM_NO_SE_MSG` and returns `NULL` fields.
#' @return A list with `sandwich_full` (Liang-Zeger cluster-robust sandwich) and
#'   `treat_block_mask` (logical vector of length `ncol(X_S)`), or `NULL` fields
#'   when `on_singular = "degrade"` and the centered Gram is singular.
#' @keywords internal
#' @noRd
.assemble_cluster_robust_sandwich <- function(
	X_final,
	y_final,
	N,
	T,
	treat_inds,
	sel_feat_inds = NULL,
	on_singular = c("stop", "degrade")
) {
	on_singular <- match.arg(on_singular)
	X_S <- if (is.null(sel_feat_inds)) {
		X_final
	} else {
		X_final[, sel_feat_inds, drop = FALSE]
	}
	y_ <- y_final[seq_len(N * T)]
	# Scaled, because lm.fit() would drop a column that varies little around a high
	# level.
	ols_fit <- stats::lm.fit(cbind(1, my_scale(X_S)), y_)
	# Rounding can make a singular Gram invertible, so the solve() in
	# .compute_cluster_robust_sandwich() alone can miss a redundant column.
	if (ols_fit$rank <= ncol(X_S)) {
		if (on_singular == "stop") {
			stop(.SINGULAR_GRAM_NO_SE_MSG, call. = FALSE)
		}
		warning(.SINGULAR_GRAM_NO_SE_MSG)
		return(list(sandwich_full = NULL, treat_block_mask = NULL))
	}
	sandwich_full <- .compute_cluster_robust_sandwich(
		X_S = X_S,
		residuals = ols_fit$residuals,
		N = N,
		T = T,
		on_singular = on_singular
	)
	if (is.null(sandwich_full)) {
		return(list(sandwich_full = NULL, treat_block_mask = NULL))
	}
	treat_block_mask <- if (is.null(sel_feat_inds)) {
		mask <- logical(ncol(X_S))
		mask[treat_inds] <- TRUE
		mask
	} else {
		sel_feat_inds %in% treat_inds
	}
	list(sandwich_full = sandwich_full, treat_block_mask = treat_block_mask)
}


#' @title Resolve the selected treatment support across estimator classes
#' @description Single-sources the class dispatch that every access-time SE path
#'   shares (`eventStudy()`, `cohortTimeATTs()`, `simultaneousCIs()`): given a
#'   fitted object, determine the selected support and the treatment-block map
#'   used to build the per-effect psi vectors. FETWFE selects in theta (fused)
#'   space and carries the treatment block of the inverse fusion transform
#'   `D^{-1}`; BETWFE selects in beta space with the identity map restricted to
#'   the selected cells; the OLS family (etwfe / twfeCovs) is unpenalized (all
#'   cells selected, identity map). This returns the superset consumed across
#'   accessors: `.event_study_core()` and `simultaneousCIs()` consume both
#'   `theta_sel` and `d_inv_treat_sel` for every class, while
#'   `cohortTimeATTs()` ignores `theta_sel` and beta-space `d_inv_treat_sel`.
#'   Returns only the SELECTION
#'   fields -- callers keep their own `X_final` / `y_final` slot reads (those are
#'   needed before `first_inds` is resolved, so folding them would reorder reads).
#' @param x A validated fitted estimator object.
#' @param treat_inds,num_treats,first_inds,G Design pieces already resolved by the
#'   caller (`first_inds` / `G` feed `.gen_inv_treat_block()` for FETWFE).
#' @param beta_hat,tes The fit's coefficient vector and treatment effects
#'   (`tes = beta_hat[treat_inds]`), used by the beta-space (BETWFE / OLS) branches.
#' @return A list: `sel_feat_inds` (integer indices, or the scalar `NA` "all
#'   features" sentinel for the OLS family), `sel_treat_inds_shifted`, `theta_sel`
#'   (selected treatment coefficients), and `d_inv_treat_sel` (the `drop = FALSE`
#'   treatment-block map on the selected columns, or `NULL` when the support is
#'   empty).
#' @keywords internal
#' @noRd
.resolve_selected_support <- function(
	x,
	treat_inds,
	num_treats,
	first_inds,
	G,
	beta_hat,
	tes
) {
	if (inherits(x, "fetwfe")) {
		# Selected support in theta-space (slopes only; drop intercept).
		theta_hat_slopes <- x$internal$theta_hat[2:(x$p + 1)]
		sel_feat_inds <- which(theta_hat_slopes != 0)
		sel_treat_inds_shifted <- which(theta_hat_slopes[treat_inds] != 0)
		theta_sel <- theta_hat_slopes[treat_inds][sel_treat_inds_shifted]
		# Treatment block of D^{-1}, threading any user-supplied fusion matrix
		# (#236) so this accessor uses the SAME transform as the fit.
		d_inv_treat <- .gen_inv_treat_block(
			num_treats = num_treats,
			first_inds = first_inds,
			G = G,
			fusion_structure = x$fusion_structure,
			d_inv_treat = x$internal$d_inv_treat
		)
		d_inv_treat_sel <- if (length(sel_treat_inds_shifted) > 0) {
			d_inv_treat[, sel_treat_inds_shifted, drop = FALSE]
		} else {
			NULL
		}
	} else if (inherits(x, "betwfe")) {
		sel_feat_inds <- which(beta_hat != 0)
		sel_treat_inds_shifted <- which(beta_hat[treat_inds] != 0)
		# OLS-family unification: tes lives in beta-space, so the fusion-inverse
		# map is the identity restricted to the selected cells.
		theta_sel <- tes[sel_treat_inds_shifted]
		d_inv_treat_sel <- if (length(sel_treat_inds_shifted) > 0) {
			diag(num_treats)[, sel_treat_inds_shifted, drop = FALSE]
		} else {
			NULL
		}
	} else {
		# etwfe / twfeCovs: pure OLS, all cells selected.
		sel_feat_inds <- NA
		sel_treat_inds_shifted <- seq_len(num_treats)
		theta_sel <- tes
		d_inv_treat_sel <- diag(num_treats)
	}
	list(
		sel_feat_inds = sel_feat_inds,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		theta_sel = theta_sel,
		d_inv_treat_sel = d_inv_treat_sel
	)
}


#' @title Recompute the Gram inverse and optional cluster sandwich on a selected
#'   support
#' @description Single-sources `getGramInv()` + optional
#'   `.assemble_cluster_robust_sandwich()` across fit time
#'   (`getCohortATTsFinal()`) and every access-time SE path (`eventStudy()`,
#'   `cohortTimeATTs()`, `simultaneousCIs()`), keeping them in lockstep.
#'
#'   The one policy difference is `on_singular`: `getCohortATTsFinal()`,
#'   `eventStudy()`, and `cohortTimeATTs()` degrade (`calc_ses = FALSE`,
#'   all-`NA` SEs), whereas `simultaneousCIs()` stops. Reachability by caller:
#'
#'   - **Access-time** callers cannot reach the singular branch on an ordinary
#'     fit (`has_valid_ses = TRUE` means the fit's own `getGramInv()` already
#'     succeeded on this support). They can reach it on an object hand-modified
#'     after construction, since method-entry validators do not check the rank
#'     of `X_final` (pinned by `test-singular-gram-call-site-policy-429.R`;
#'     `test-recompute-gram-sandwich-400.R` tests the helper synthetically).
#'   - **Fit time** (`getCohortATTsFinal()`) performs the first inversion, and
#'     its degrade branch is reachable through an ordinary public fit: the OLS
#'     `anyNA(beta_hat_slopes)` gate in `R/etwfe_core.R` runs `lm()` on the
#'     centered, scaled design at `lm.fit`'s `1e-7` QR tolerance, and the guard
#'     in `getGramInv()` is stricter. Near-collinear covariates can pass `lm()`
#'     and degrade in `getGramInv()`. Exact duplicates are caught by
#'     that gate in the OLS cores (`etwfe()`, `twfeCovs()`) only; the bridge
#'     estimators (`fetwfe()`, `betwfe()`) fit them without complaint
#'     (`test-fit-time-singular-gram-degrade-400.R`).
#' @param X_final,y_final,N,T,treat_inds,num_treats Fit-design pieces, forwarded to
#'   `getGramInv()` / `.assemble_cluster_robust_sandwich()`.
#' @param sel_feat_inds Integer indices of the selected features, or the scalar
#'   `NA` "all features" sentinel `getGramInv()` expects (translated to `NULL` for
#'   the NULL-native sandwich).
#' @param sel_treat_inds_shifted Integer indices of the selected treatment
#'   coefficients within the treatment block.
#' @param se_type `"cluster"` builds the sandwich; anything else skips it.
#' @param on_singular `"degrade"` (default) returns `calc_ses = FALSE` on a
#'   singular Gram; `"stop"` errors with `stop_message`.
#' @param stop_message The exact error string for `on_singular = "stop"`.
#' @return A list: `gram_inv`, `calc_ses` (logical), `sandwich_full` (or `NULL`),
#'   `treat_block_mask` (or `NULL`).
#' @keywords internal
#' @noRd
.recompute_gram_and_sandwich <- function(
	X_final,
	y_final,
	N,
	T,
	treat_inds,
	num_treats,
	sel_feat_inds,
	sel_treat_inds_shifted,
	se_type,
	on_singular = c("degrade", "stop"),
	stop_message = NULL
) {
	on_singular <- match.arg(on_singular)
	# Validate at entry (rather than inside the singular branch): `stop(NULL)`
	# emits an empty message, `nzchar(NA)` is `TRUE` (so `!is.na()` is needed),
	# and `length == 1L` prevents `stop()` from pasting multiple strings.
	if (on_singular == "stop") {
		stopifnot(
			is.character(stop_message),
			length(stop_message) == 1L,
			!is.na(stop_message),
			nzchar(stop_message)
		)
	}
	res_gram <- getGramInv(
		N = N,
		T = T,
		X_final = X_final,
		sel_feat_inds = sel_feat_inds,
		treat_inds = treat_inds,
		num_treats = num_treats,
		sel_treat_inds_shifted = sel_treat_inds_shifted,
		calc_ses = TRUE
	)
	gram_inv <- res_gram$gram_inv
	calc_ses <- res_gram$calc_ses
	if (!isTRUE(calc_ses) && on_singular == "stop") {
		stop(stop_message, call. = FALSE)
	}
	sandwich_full <- NULL
	treat_block_mask <- NULL
	if (identical(se_type, "cluster") && isTRUE(calc_ses)) {
		# The "all features" sentinel is scalar `NA` (or `NULL`); an empty
		# support would fall through `any(!is.na(...))` to `NULL` ("all
		# features"), the exact inverse.
		stopifnot(is.null(sel_feat_inds) || length(sel_feat_inds) > 0L)
		sel_arg <- if (any(!is.na(sel_feat_inds))) sel_feat_inds else NULL
		res_cl <- .assemble_cluster_robust_sandwich(
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			treat_inds = treat_inds,
			sel_feat_inds = sel_arg,
			on_singular = "degrade"
		)
		if (is.null(res_cl$sandwich_full)) {
			if (on_singular == "stop") {
				stop(stop_message, call. = FALSE)
			}
			gram_inv <- NA
			calc_ses <- FALSE
		} else {
			sandwich_full <- res_cl$sandwich_full
			treat_block_mask <- res_cl$treat_block_mask
		}
	}
	list(
		gram_inv = gram_inv,
		calc_ses = calc_ses,
		sandwich_full = sandwich_full,
		treat_block_mask = treat_block_mask
	)
}


#' @title Calculate Overall ATT and its Standard Error (Version 2)
#' @description Computes the overall Average Treatment Effect on the Treated
#'   (ATT) by taking a weighted average of cohort-specific ATTs. It also
#'   calculates the standard error for this overall ATT, potentially considering
#'   variability from estimated cohort probabilities.
#'
#' The overall Average Treatment Effect on the Treated is
#' \deqn{\widehat{\text{ATT}}
#'       \;=\;
#'       \sum_{g=1}^{G}\widehat{\tau}_{\text{ATT},g}\,
#'                     \widehat{\pi}_{g\mid\tau},}
#' a weighted mean of cohort-specific ATTs with weights
#' \(\widehat{\pi}_{g\mid\tau}=N_g/N_\tau\).
#' The variance has **three pieces**
#'
#' * *Term 1* - randomness from \(\widehat\theta\):
#'   \(\sigma^{2}(NT)^{-1}\psi_{\text{att}}^{\!\top}\widehat G^{-1}\psi_{\text{att}}\)
#'   with \(\psi_{\text{att}}=\Psi\,\widehat\pi\) and
#'   \(\Psi=(\psi_1,\dots,\psi_R)\).
#' * *Term 2* - randomness from \(\widehat\pi\) itself.
#'   It equals \(N^{-1}\theta_{\text{sel}}^{\!\top}J^{\!\top}
#'   \widehat\Sigma_\pi J\theta_{\text{sel}}\); Details say how it combines
#'   with the other terms.
#' * *Term 3* - randomness from the estimated cohort covariate means
#'   (`mean_if`), added to Term 1.
#' @param sig_eps_sq Numeric scalar; variance of the idiosyncratic error term.
#' @param N Integer; total number of units.
#' @param T Integer; total number of time periods.
#' @param G Integer; total number of treated cohorts.
#' @param num_treats Integer; total number of base treatment effect parameters.
#' @param cohort_tes Numeric vector; estimated ATTs for each of the `G` cohorts.
#' (Simple average of all of the estimated treatment effects for each cohort
#' across time.)
#' @param cohort_probs Numeric vector; weights for each cohort, typically
#'   estimated probabilities of belonging to cohort `g` conditional on being
#'   treated. Length `G`. Sums to 1.
#' @param psi_mat Numeric matrix; matrix where column `g` is `psi_g` (from
#'   `getCohortATTsFinal`). Dimensions: `length(sel_treat_inds_shifted)` x `G`.
#' @param gram_inv Numeric matrix; inverse of the Gram matrix for selected
#'   treatment effect features.
#' @param sel_treat_inds_shifted Integer vector; indices of selected treatment
#'   effects within the `num_treats` block (shifted to start from 1).
#' @param d_inv_treat_sel Numeric matrix; block of the inverse fusion matrix for
#'   selected treatment effects.
#' @param cohort_probs_overall Numeric vector; estimated marginal probabilities
#'   of belonging to each treated cohort P(W=g). Length `G`.
#' @param first_inds Integer vector; indices of the first treatment effect for
#'   each cohort.
#' @param theta_hat_treat_sel Numeric vector; estimated coefficients in
#'   transformed (fused) space for selected treatment effects.
#' @param calc_ses Logical; if `TRUE`, calculate standard errors.
#' @param indep_probs Logical; if `TRUE`, assumes `cohort_probs` (and
#'   `cohort_probs_overall`) were estimated from an independent sample. Details
#'   say how this changes the standard error.
#' @param se_type Character; one of `"default"` (tight Gaussian variance under
#'   Assumption (Psi-IF), Theorem (c$'$)), `"conservative"` (Cauchy-Schwarz
#'   upper bound from Theorem (c) for non-(Psi-IF) propensity estimators), or
#'   `"cluster"` (experimental unit-clustered Liang-Zeger sandwich SE;
#'   overrides the model-based `V_1` only, still uses the tight combination).
#'   Default `"default"`.
#' @param sandwich_full Numeric matrix (or `NULL`); the full cluster-robust
#'   sandwich variance on the selected support, as returned by
#'   `getCohortATTsFinal()`. Required when `se_type = "cluster"` and
#'   `calc_ses = TRUE`.
#' @param treat_block_mask Logical vector (or `NULL`) of length
#'   `nrow(sandwich_full)`, marking which selected columns correspond to
#'   treatment-effect features. Required when `se_type = "cluster"` and
#'   `calc_ses = TRUE`.
#' @param mean_if Numeric matrix from `.treat_coef_mean_if()`, or `NULL` when
#'   standard errors are not computed or omitted.
#' @return A list containing:
#'   \item{att_hat}{Numeric scalar; the estimated overall ATT.}
#'   \item{att_te_se}{Numeric scalar; the standard error for `att_hat`. NA if
#'     `calc_ses` is `FALSE`.}
#'   \item{att_te_se_no_prob}{Numeric scalar; standard error for `att_hat`
#'     ignoring variability from estimating cohort probabilities (i.e.,
#'     `sqrt(att_var_1 + att_var_3)`). NA if `calc_ses` is `FALSE`.}
#'   \item{att_var_1}{Numeric scalar; the Kock-2013 regression-coefficient
#'     variance contribution. Maps to paper's `V_1 := sigma^2 * alpha' * Sigma^{-1} * alpha`
#'     (per-unit-scale `V_1 = N * att_var_1`). NA if `calc_ses` is `FALSE`.}
#'   \item{att_var_2}{Numeric scalar; the propensity-score variance
#'     contribution. Maps to paper's `V_2 := v_psi(beta_0, S)`. NA if
#'     `calc_ses` is `FALSE`.}
#'   \item{att_var_3}{Numeric scalar; the contribution of the estimated cohort
#'     covariate means. Maps to paper's `V_3 := v_mu(alpha)`. NA if
#'     `calc_ses` is `FALSE`.}
#' @details Combines `att_var_1` (`.compute_att_var1()`), `att_var_2`
#'   (`getSecondVarTermDataApp()`) and `att_var_3` (`.cohort_mean_var()`) via
#'   `.combine_att_variance()`: tight Gaussian
#'   sum when `indep_probs = TRUE` or when `indep_probs = FALSE` with
#'   `se_type != "conservative"` (Theorem `te.asym.norm.thm`(c$'$) for the cohort
#'   sample proportions), and Theorem (c) Cauchy-Schwarz bound under
#'   `se_type = "conservative"` with `indep_probs = FALSE`.
#' @seealso \code{getSecondVarTermDataApp()}
#' @keywords internal
#' @noRd
getTeResults2 <- function(
	sig_eps_sq,
	N,
	T,
	G,
	num_treats,
	cohort_tes,
	cohort_probs,
	psi_mat,
	gram_inv,
	sel_treat_inds_shifted,
	d_inv_treat_sel,
	cohort_probs_overall,
	first_inds,
	theta_hat_treat_sel,
	calc_ses,
	indep_probs = FALSE,
	se_type = "default",
	sandwich_full = NULL,
	treat_block_mask = NULL,
	mean_if = NULL
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)

	stopifnot(all(!is.na(cohort_probs)))

	att_hat <- as.numeric(cohort_tes %*% cohort_probs)

	if (calc_ses) {
		stopifnot(all(!is.na(psi_mat)))
		stopifnot(!is.na(sig_eps_sq))
		stopifnot(all(!is.na(gram_inv)))

		att_var_1 <- .compute_att_var1(
			psi_mat = psi_mat,
			cohort_probs = cohort_probs,
			se_type = se_type,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask,
			sig_eps_sq = sig_eps_sq,
			gram_inv = gram_inv,
			N = N,
			T = T,
			label = "getTeResults2/att_var_1"
		)

		stopifnot(!is.na(att_var_1))

		# Second variance term: convergence of cohort membership probabilities
		att_var_2 <- getSecondVarTermDataApp(
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			d_inv_treat_sel = d_inv_treat_sel,
			cohort_probs_overall = cohort_probs_overall,
			first_inds = first_inds,
			theta_hat_treat_sel = theta_hat_treat_sel,
			num_treats = num_treats,
			N = N,
			T = T,
			G = G
		)

		stopifnot(!is.na(att_var_2))
		att_var_3 <- .cohort_mean_var(mean_if, psi_mat %*% cohort_probs)
	} else {
		att_var_1 <- NA_real_
		att_var_2 <- NA_real_
		att_var_3 <- NA_real_
	}

	return(.assemble_te_results(
		att_hat = att_hat,
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		att_var_3 = att_var_3,
		indep_probs = indep_probs,
		se_type = se_type,
		calc_ses = calc_ses
	))
}

#' @title Call a treatment-effect function by NAME, with symbol arguments
#' @description Calls `te_fn_name` by symbol name with symbol arguments so any
#'   `stopifnot()` or error raised inside `getTeResultsOLS()` /
#'   `getTeResults2()` names the function and carries short argument names
#'   rather than inlined matrices (#431 item 2). `do.call("getTeResultsOLS",
#'   args)` is not equivalent: passing the name as a string restores the
#'   function name in the error, but `do.call()` still inlines every argument
#'   value into the constructed call attached to the condition object.
#'
#'   `list2env()` binds each argument value to its name in a fresh environment
#'   whose parent is `<namespace:fetwfe>` (`parent.env(environment())`), and
#'   `eval()` evaluates the symbol-built call there. The `stopifnot()` requires
#'   unique non-empty names (rejecting positional matching); it does not check
#'   syntactic validity (`as.name()` accepts non-syntactic names such as
#'   `"not a name"`, `"if"`, and `"_x"`).
#' @param te_fn_name Character scalar; the name of the treatment-effect function
#'   to call (`"getTeResults2"` or `"getTeResultsOLS"`).
#' @param args Named list of arguments; every element must carry a unique,
#'   non-empty name.
#' @return Whatever the named function returns.
#' @keywords internal
#' @noRd
.call_te <- function(te_fn_name, args) {
	stopifnot(
		is.character(te_fn_name),
		length(te_fn_name) == 1L,
		!is.na(te_fn_name),
		nzchar(te_fn_name),
		is.list(args),
		!is.null(names(args)),
		all(nzchar(names(args))),
		!anyDuplicated(names(args))
	)
	env <- list2env(args, parent = parent.env(environment()))
	eval(
		as.call(c(
			list(as.name(te_fn_name)),
			stats::setNames(lapply(names(args), as.name), names(args))
		)),
		env
	)
}

#' @title Compute the in-sample / independent overall-ATT pair
#' @description Single-sources the ATT-pair tail shared by the three estimator
#'   cores (`fetwfe_core`, `betwfe_core`, `.ols_estimator_core`): call the
#'   treatment-effect function once in-sample (`indep_probs = FALSE`), pull the
#'   in-sample ATT fields, then — when independent count data is available —
#'   call it again with the independent cohort probabilities (`indep_probs =
#'   TRUE`) for the independent fields, else `NA`-fill them. The two cores
#'   using `getTeResultsOLS()` and the one using `getTeResults2()` differ only in
#'   the treatment-effect function and its per-function arguments, so the
#'   function is named by `te_fn_name` and its arguments are threaded through
#'   `.call_te()` — which calls it by name with symbol arguments, so an
#'   assertion failure inside it names that function and keeps its condition
#'   object small (#431 item 2).
#' @param te_fn_name Character scalar; the name of the treatment-effect function
#'   to call (`"getTeResults2"` or `"getTeResultsOLS"`).
#' @param base_args Named list of the arguments common to both calls (everything
#'   except `cohort_probs`, `cohort_probs_overall`, and `indep_probs`).
#' @param in_sample_probs Named list `list(cohort_probs = ..., cohort_probs_overall
#'   = ...)` for the in-sample call.
#' @param indep_probs_args Named list `list(cohort_probs = ..., cohort_probs_overall
#'   = ...)` for the independent call.
#' @param indep_count_data_available Logical; if `FALSE`, the independent
#'   fields are `NA` and the treatment-effect function is called only once.
#' @param assert_att_se Logical; when `TRUE`, `stopifnot(!is.na(att_se))` after the
#'   in-sample call (the `(q < 1) & calc_ses` guard the bridge cores apply).
#' @param indep_precheck Optional zero-argument function run at the top of the
#'   independent branch (betwfe's `psi_mat`/`tes` dimension check); `NULL` to skip.
#' @return A named list with `in_sample_att_hat`, `in_sample_att_se`,
#'   `in_sample_att_se_no_prob`, `in_sample_att_var_1` to `in_sample_att_var_3`,
#'   `indep_att_hat`, `indep_att_se`, and `indep_att_var_1` to `indep_att_var_3`.
#' @keywords internal
#' @noRd
.compute_att_pair <- function(
	te_fn_name,
	base_args,
	in_sample_probs,
	indep_probs_args,
	indep_count_data_available,
	assert_att_se = FALSE,
	indep_precheck = NULL
) {
	in_sample_te_results <- .call_te(
		te_fn_name,
		c(base_args, in_sample_probs, list(indep_probs = FALSE))
	)

	out <- list(
		in_sample_att_hat = in_sample_te_results$att_hat,
		in_sample_att_se = in_sample_te_results$att_te_se,
		in_sample_att_se_no_prob = in_sample_te_results$att_te_se_no_prob,
		in_sample_att_var_1 = in_sample_te_results$att_var_1,
		in_sample_att_var_2 = in_sample_te_results$att_var_2,
		in_sample_att_var_3 = in_sample_te_results$att_var_3
	)

	if (assert_att_se) {
		stopifnot(!is.na(out$in_sample_att_se))
	}

	if (indep_count_data_available) {
		if (!is.null(indep_precheck)) {
			indep_precheck()
		}
		indep_te_results <- .call_te(
			te_fn_name,
			c(base_args, indep_probs_args, list(indep_probs = TRUE))
		)
		out$indep_att_hat <- indep_te_results$att_hat
		out$indep_att_se <- indep_te_results$att_te_se
		out$indep_att_var_1 <- indep_te_results$att_var_1
		out$indep_att_var_2 <- indep_te_results$att_var_2
		out$indep_att_var_3 <- indep_te_results$att_var_3
	} else {
		out$indep_att_hat <- NA_real_
		out$indep_att_se <- NA_real_
		out$indep_att_var_1 <- NA_real_
		out$indep_att_var_2 <- NA_real_
		out$indep_att_var_3 <- NA_real_
	}

	out
}

#' @title Compute the first ATT variance term (theta-convergence)
#' @description Shared by `getTeResultsOLS()` and `getTeResults2()`: the
#'   `att_var_1` piece of the overall-ATT variance. The cluster branch floors the
#'   Liang-Zeger sandwich quadratic form at zero (#84 item 9, with the #139
#'   two-tier diagnostic via `.floor_cluster_quad()`); the non-cluster branch is
#'   the model-based `sigma^2 psi' Gram^{-1} psi / (N T)`.
#' @param psi_mat Numeric matrix; the per-cohort psi columns.
#' @param cohort_probs Numeric vector of within-treated cohort probabilities.
#' @param se_type One of `"default"`, `"conservative"`, `"cluster"`.
#' @param sandwich_full,treat_block_mask Cluster-robust sandwich and its
#'   treatment-block mask (required, and used, only when `se_type == "cluster"`).
#' @param sig_eps_sq,gram_inv,N,T Inputs to the model-based (non-cluster) branch.
#' @param label Character; the call-site label passed to `.floor_cluster_quad()`
#'   so its diagnostic names the originating function.
#' @return Numeric scalar `att_var_1`.
#' @keywords internal
#' @noRd
.compute_att_var1 <- function(
	psi_mat,
	cohort_probs,
	se_type,
	sandwich_full,
	treat_block_mask,
	sig_eps_sq,
	gram_inv,
	N,
	T,
	label
) {
	psi_att <- psi_mat %*% cohort_probs

	if (identical(se_type, "cluster")) {
		stopifnot(!is.null(sandwich_full))
		stopifnot(!is.null(treat_block_mask))
		stopifnot(is.logical(treat_block_mask))
		stopifnot(length(treat_block_mask) == nrow(sandwich_full))
		stopifnot(sum(treat_block_mask) == nrow(psi_mat))

		psi_att_full <- numeric(length(treat_block_mask))
		psi_att_full[treat_block_mask] <- psi_att

		# The Liang-Zeger sandwich is PSD in exact arithmetic; `.floor_cluster_quad()`
		# floors rounding-induced negatives (so downstream `sqrt()` cannot NaN) and
		# applies the two-tier diagnostic.
		.floor_cluster_quad(
			as.numeric(t(psi_att_full) %*% sandwich_full %*% psi_att_full),
			label
		)
	} else {
		.floor_variance_diag(
			sig_eps_sq *
				as.numeric(t(psi_att) %*% gram_inv %*% psi_att) /
				(N * T),
			paste0(label, "_model")
		)
	}
}

#' @title Assemble the `getTeResults*()` return list
#' @description Shared by `getTeResultsOLS()` and `getTeResults2()`: combines the
#'   three variance pieces into `att_te_se` and packages the result. When
#'   `calc_ses` is `FALSE` every SE / variance slot is `NA`. The tight Gaussian
#'   sum of the three is used for the independent-sample case
#'   and the same-data (Psi-IF) case (`se_type` default / cluster); the
#'   Cauchy-Schwarz bound is reserved for `se_type == "conservative"` (see
#'   `.combine_att_variance()` and Theorem `te.asym.norm.thm`(c$'$)).
#' @param att_hat Numeric scalar; the overall ATT point estimate.
#' @param att_var_1,att_var_2,att_var_3 The variance terms (or `NA` when
#'   `!calc_ses`).
#' @param indep_probs,se_type Inputs to `.combine_att_variance()`.
#' @param calc_ses Logical; whether standard errors were computed.
#' @return A list with `att_hat`, `att_te_se`, `att_te_se_no_prob`, `att_var_1`,
#'   `att_var_2`, and `att_var_3`.
#' @keywords internal
#' @noRd
.assemble_te_results <- function(
	att_hat,
	att_var_1,
	att_var_2,
	att_var_3,
	indep_probs,
	se_type,
	calc_ses
) {
	if (calc_ses) {
		att_te_se <- sqrt(
			.combine_att_variance(
				att_var_1 + att_var_3,
				att_var_2,
				indep_probs,
				se_type
			)
		)
		att_te_se_no_prob <- sqrt(att_var_1 + att_var_3)
	} else {
		att_te_se <- NA_real_
		att_te_se_no_prob <- NA_real_
	}

	return(list(
		att_hat = att_hat,
		att_te_se = att_te_se,
		att_te_se_no_prob = att_te_se_no_prob,
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		att_var_3 = att_var_3
	))
}


#' @title Calculate Psi Vector and D-inverse Block for Cohort ATT (Fused Case)
#' @description Computes the `psi_g` vector and the relevant block of the
#'   inverse fusion transformation matrix (`d_inv_treat_sel`) for a specific
#'   cohort `g`. These are used in standard error calculations for the cohort's
#'   Average Treatment Effect on the Treated (ATT) when fusion penalization
#'   has been applied.
#'
#' For a treated cohort \(g\) let
#' \(M_g=T-g+1\) be the number of post-treatment periods.
#' The CATT is the *simple average*
#' \(M_g^{-1}\sum_{t=g}^{T}\tau_{\text{ATT}}(g,t)\).
#' In the fused basis each \(\tau_{\text{ATT}}(g,t)\) is a row of
#' \(D^{(2)}(\mathcal G)^{-1}\widehat\theta\),
#' so the averaging weights are the **row-means** of the corresponding block
#' of the inverse fusion matrix.
#' This helper:
#'
#' * extracts those rows (`first_ind_g:last_ind_g`) from
#'   `d_inv_treat`,
#' * averages them column-wise to form \(\psi_g\),
#' * returns the block itself (`d_inv_treat_sel`) because later routines need
#'   it for probability-variance propagation.
#' @param first_ind_g Integer; the index of the first treatment effect parameter
#'   for cohort `g` within the original `num_treats` block (1-based).
#' @param last_ind_g Integer; the index of the last treatment effect parameter
#'   for cohort `g` within the original `num_treats` block (1-based).
#' @param sel_treat_inds_shifted Integer vector; indices (1-based) of the
#'   treatment effects that were selected by the model, relative to the start
#'   of the `num_treats` block. E.g., if original indices 5, 7 were selected
#'   from a block starting at index 1, this would be c(5, 7).
#' @param d_inv_treat Numeric matrix; the full inverse two-way fusion
#'   transformation matrix for all `num_treats` treatment effects. Dimensions:
#'   `num_treats` x `num_treats`.
#' @return A list containing:
#'   \item{psi_g}{Numeric vector. It's the column means of the sub-matrix of
#'     `d_inv_treat` corresponding to rows `first_ind_g:last_ind_g` and columns
#'     specified by `sel_treat_inds_shifted`. If `first_ind_g == last_ind_g`,
#'     it's just that specific row of `d_inv_treat` (subsetted by selected columns).}
#'   \item{d_inv_treat_sel}{Numeric matrix. The sub-matrix of `d_inv_treat`
#'     with rows `first_ind_g:last_ind_g` and columns corresponding to
#'     `sel_treat_inds_shifted`.}
#' @details If only one transformed treatment coefficient was selected, both the
#'   mean and the returned block are forced to the correct 1 x 1 or 1 x `k`
#'   shape so higher-level code can `rbind()` the blocks without special cases.
#' @seealso \code{getCohortATTsFinal()}
#' @keywords internal
#' @noRd
getPsiGFused <- function(
	first_ind_g,
	last_ind_g,
	sel_treat_inds_shifted,
	d_inv_treat
) {
	stopifnot(length(sel_treat_inds_shifted) >= 1)
	stopifnot(last_ind_g >= first_ind_g)

	if (last_ind_g > first_ind_g) {
		if (length(sel_treat_inds_shifted) > 1) {
			psi_g <- colMeans(d_inv_treat[
				first_ind_g:last_ind_g,
				sel_treat_inds_shifted
			])
		} else {
			psi_g <- mean(d_inv_treat[
				first_ind_g:last_ind_g,
				sel_treat_inds_shifted
			])
		}
		if (length(sel_treat_inds_shifted) == 1) {
			# Coerce to a 1-column matrix for downstream rbind().
			d_inv_treat_sel <- matrix(
				d_inv_treat[first_ind_g:last_ind_g, sel_treat_inds_shifted],
				ncol = 1
			)
		} else {
			d_inv_treat_sel <- d_inv_treat[
				first_ind_g:last_ind_g,
				sel_treat_inds_shifted
			]
		}
	} else {
		psi_g <- d_inv_treat[first_ind_g:last_ind_g, sel_treat_inds_shifted]
		# Coerce to a 1-row matrix for downstream rbind().
		d_inv_treat_sel <- matrix(
			d_inv_treat[first_ind_g:last_ind_g, sel_treat_inds_shifted],
			nrow = 1
		)
	}

	stopifnot(is.matrix(d_inv_treat_sel))

	return(list(psi_g = psi_g, d_inv_treat_sel = d_inv_treat_sel))
}


#' @title Calculate Second Variance Term for ATT Standard Error (Data Application)
#' @description Computes the second component of the variance for the Average
#'   Treatment Effect on the Treated (ATT). This component accounts for the
#'   variability due to the estimation of cohort membership probabilities.
#' Computes **Term 2** of the overall-ATT variance:
#' \deqn{\frac{1}{N}\,
#'       \hat\theta_{\!\text{sel}}^{\!\top}
#'       J^{\!\top}\widehat\Sigma_\pi J
#'       \hat\theta_{\!\text{sel}},}
#' where
#' \itemize{
#'   \item \(\widehat\Sigma_\pi\) is the multinomial covariance of the
#'         cohort-count vector
#'         (\(\widehat\pi_g(1-\widehat\pi_g)\) on the diagonal,
#'         \(-\widehat\pi_g\widehat\pi_s\) off-diagonal).
#'   \item \(J\) is the Jacobian of the weighting function
#'         \(f_g(\pi)=\pi_g/\sum_{k}\pi_k\) evaluated at
#'         \(\widehat\pi\), from `.build_jacobian()`.
#'   \item Each column of `d_inv_treat_sel` is a selected **transformed**
#'         treatment coefficient; row-averaging over the rows belonging to
#'         cohort \(s\) produces the part of \(J\) that multiplies
#'         \(\theta_{\text{sel}}\).
#' }
#' @param sel_treat_inds_shifted Integer vector; indices of the selected
#'   treatment effects within the `num_treats` block, shifted to start from 1.
#' @param cohort_probs_overall Numeric vector; estimated marginal probabilities
#'   of belonging to each treated cohort (P(W=g)). Length `G`.
#' @param first_inds Integer vector; indices of the first treatment effect for
#'   each cohort within the `num_treats` block.
#' @param theta_hat_treat_sel Numeric vector; estimated coefficients in the
#'   transformed (fused) space, corresponding only to the selected treatment
#'   effects.
#' @param num_treats Integer; total number of base treatment effect parameters.
#' @param N Integer; total number of units.
#' @param T Integer; total number of time periods.
#' @param G Integer; total number of treated cohorts.
#' @param d_inv_treat_sel Numeric matrix; the relevant block of the inverse
#'   two-way fusion transformation matrix corresponding to selected treatment
#'   effects. Dimensions: `num_treats` (or fewer if selection occurs) x
#'   `length(sel_treat_inds_shifted)`.
#' @return A numeric scalar representing the second variance component for the
#'   ATT.
#' @seealso \code{getTeResults2()}
#' @keywords internal
#' @noRd
getSecondVarTermDataApp <- function(
	sel_treat_inds_shifted,
	cohort_probs_overall,
	first_inds,
	theta_hat_treat_sel,
	num_treats,
	N,
	T,
	G,
	d_inv_treat_sel
) {
	stopifnot(all(!is.na(d_inv_treat_sel)))
	stopifnot(ncol(d_inv_treat_sel) == length(sel_treat_inds_shifted))
	stopifnot(length(theta_hat_treat_sel) == length(sel_treat_inds_shifted))

	# Multinomial covariance matrix for the sample cohort proportions.
	Sigma_pi_hat <- .multinomial_cov(cohort_probs_overall[1:G])

	stopifnot(nrow(Sigma_pi_hat) == G)
	stopifnot(ncol(Sigma_pi_hat) == G)

	jacobian_mat <- .build_jacobian(
		cohort_probs_overall = cohort_probs_overall,
		G = G,
		d_inv_treat_sel = d_inv_treat_sel,
		mode = "scalar_block_avg",
		first_inds = first_inds,
		num_treats = num_treats
	)

	# Floor and diagnose `att_var_2`; see `getSecondVarTermOLS()` for the
	# PSD/conservative-branch rationale and why `remedy = NULL`.
	att_var_2 <- .floor_cohort_prob_var(
		T *
			as.numeric(
				t(theta_hat_treat_sel) %*%
					t(jacobian_mat) %*%
					Sigma_pi_hat %*%
					jacobian_mat %*%
					theta_hat_treat_sel
			) /
			(N * T),
		"getSecondVarTermDataApp/att_var_2",
		remedy = NULL
	)

	return(att_var_2)
}


# .build_jacobian
#' @title Unified multinomial-weight Jacobian builder
#' @description
#' Single home for the cohort-weight-function Jacobian \eqn{J} used by the
#' package's Term-2 (cohort-probability) variance machinery across
#' `getSecondVarTermOLS()`, `getSecondVarTermDataApp()`,
#' `.event_study_var2()` in `R/event_study.R`, and `simultaneousCIs()` (#192).
#' All four sites implement the same
#' delta-method gradient of \eqn{f_g(\pi)=\pi_g/\sum_k \pi_k}; the column-index
#' off-diagonal coefficient \eqn{J_{rs}=-\pi_s/S^2} matches the explicit Jacobian
#' in the proof of paper Theorem 6.1 (label `main.te.cons.thm`).
#' @param cohort_probs_overall Numeric vector of length `G`; marginal cohort
#'   probabilities P(W = g). For `mode = "per_effect_masked"` the caller passes
#'   the full (un-masked) vector; this helper masks to `V_e` internally.
#' @param G Integer; number of treated cohorts.
#' @param d_inv_treat_sel Numeric matrix (`num_treats` x `p_sel`) or `NULL`.
#'   `NULL` selects the OLS-family G x G identity path (`getSecondVarTermOLS()`);
#'   non-`NULL` selects the G x `p_sel` path (block-averaged for
#'   `scalar_block_avg` in `getSecondVarTermDataApp()`, single-row for
#'   `per_effect_masked` across `fetwfe`/`etwfe`/`betwfe` in
#'   `.event_study_var2()` and `simultaneousCIs()`).
#' @param mode Character; one of `"scalar_block_avg"` (cohort-block averaging,
#'   used by the two overall-ATT Term-2 helpers) or `"per_effect_masked"`
#'   (per-event-time single-row masked construction, used by the event-study
#'   Term-2 helper and `simultaneousCIs()`).
#' @param V_e Integer vector; required for `mode = "per_effect_masked"`. The
#'   cohorts valid at the event time (`which(cohort_offsets_int <= T - e)`).
#' @param first_inds Integer vector of length `G`; required for all
#'   `mode = "per_effect_masked"` paths (`fetwfe`, `etwfe`, `betwfe`) and for
#'   the FETWFE `scalar_block_avg` path. Index of the first treatment effect
#'   for each cohort within the `num_treats` block.
#' @param e Integer; required for `mode = "per_effect_masked"`. The event-time
#'   offset.
#' @param num_treats Integer; total number of base treatment effect parameters.
#'   Required for the FETWFE `scalar_block_avg` path (cohort-block indexing).
#' @return A numeric matrix: G x G when `d_inv_treat_sel` is `NULL`, otherwise
#'   G x `ncol(d_inv_treat_sel)`. For `mode = "per_effect_masked"` with
#'   `|V_e| <= 1` (or zero masked mass) the all-zero matrix is returned (the
#'   single-cohort weight is 1, so the Jacobian rows vanish).
#' @keywords internal
#' @noRd
.build_jacobian <- function(
	cohort_probs_overall,
	G,
	d_inv_treat_sel = NULL,
	mode = c("scalar_block_avg", "per_effect_masked"),
	V_e = NULL,
	first_inds = NULL,
	e = NULL,
	num_treats = NULL
) {
	mode <- match.arg(mode)

	if (mode == "scalar_block_avg") {
		stopifnot(length(cohort_probs_overall) == G)
		stopifnot(sum(cohort_probs_overall) < 1)

		if (is.null(d_inv_treat_sel)) {
			# OLS-family path: G x G Jacobian; column g is -pi_g/S^2 off-diagonal
			# and (S - pi_g)/S^2 on the diagonal.
			jacobian_mat <- matrix(as.numeric(NA), nrow = G, ncol = G)
			for (g in 1:G) {
				col_g_val <- -cohort_probs_overall[g] /
					sum(cohort_probs_overall)^2
				jacobian_mat[, g] <- rep(col_g_val, G)
				cons_g <- (sum(cohort_probs_overall) -
					cohort_probs_overall[g]) /
					sum(cohort_probs_overall)^2
				jacobian_mat[g, g] <- cons_g
			}
			stopifnot(all(!is.na(jacobian_mat)))
			return(jacobian_mat)
		}

		# FETWFE path: G x p_sel Jacobian; row g averages the d_inv_treat_sel
		# rows of each cohort block, weighted by the delta-method gradient.
		stopifnot(!is.null(first_inds), !is.null(num_treats))
		p_sel <- ncol(d_inv_treat_sel)
		jacobian_mat <- matrix(as.numeric(NA), nrow = G, ncol = p_sel)

		sel_inds <- list()
		for (g in 1:G) {
			sel_inds[[g]] <- .cohort_block_inds(g, G, first_inds, num_treats)
			if (g > 1) {
				stopifnot(min(sel_inds[[g]]) > max(sel_inds[[g - 1]]))
				stopifnot(length(sel_inds[[g]]) <= length(sel_inds[[g - 1]]))
			}
		}
		stopifnot(all.equal(unlist(sel_inds), 1:num_treats))

		for (g in 1:G) {
			cons_g <- (sum(cohort_probs_overall) -
				cohort_probs_overall[g]) /
				sum(cohort_probs_overall)^2

			if (p_sel > 1) {
				jacobian_mat[g, ] <- cons_g *
					colMeans(d_inv_treat_sel[sel_inds[[g]], , drop = FALSE])
			} else {
				jacobian_mat[g, ] <- cons_g *
					mean(d_inv_treat_sel[sel_inds[[g]], , drop = FALSE])
			}

			for (g_double_prime in setdiff(1:G, g)) {
				cons_g_double_prime <- cohort_probs_overall[g_double_prime] /
					sum(cohort_probs_overall)^2

				jacobian_mat[g, ] <- jacobian_mat[g, ] -
					cons_g_double_prime *
						colMeans(d_inv_treat_sel[
							sel_inds[[g_double_prime]],
							,
							drop = FALSE
						])
			}
		}
		stopifnot(all(!is.na(jacobian_mat)))
		return(jacobian_mat)
	}

	# mode == "per_effect_masked": G x p_sel Jacobian for event-time `e`'s V_e,
	# with cohort_probs_overall masked to zero outside V_e. Rows for
	# g not in V_e are left at zero.
	stopifnot(
		!is.null(V_e),
		!is.null(first_inds),
		!is.null(e),
		!is.null(d_inv_treat_sel)
	)
	masked <- numeric(G)
	masked[V_e] <- cohort_probs_overall[V_e]
	S_V <- sum(masked)
	if (!is.finite(S_V) || S_V <= 0 || length(V_e) <= 1L) {
		return(matrix(0, nrow = G, ncol = ncol(d_inv_treat_sel)))
	}
	jacobian_e <- matrix(0, nrow = G, ncol = ncol(d_inv_treat_sel))
	for (g in V_e) {
		cons_g <- (S_V - masked[g]) / S_V^2
		jacobian_e[g, ] <- cons_g * d_inv_treat_sel[first_inds[g] + e, ]
		for (g_prime in setdiff(V_e, g)) {
			cons_off <- masked[g_prime] / S_V^2
			jacobian_e[g, ] <- jacobian_e[g, ] -
				cons_off * d_inv_treat_sel[first_inds[g_prime] + e, ]
		}
	}
	jacobian_e
}


#' @title K x K regression-coefficient covariance block (Sigma_1)
#' @description
#' The K-effect generalization of the scalar `att_var_1` formula in
#' `getTeResults2()` / `getTeResultsOLS()`. Given a `p_sel x K` matrix `Psi`
#' whose column `k` is effect `k`'s contrast on the selected
#' treatment-effect support, returns the K x K block
#' `sig_eps_sq / (N*T) * t(Psi) %*% gram_inv %*% Psi` (model-based path) or,
#' under `se_type = "cluster"`, the zero-padded cluster-robust sandwich form
#' `t(Psi_full) %*% sandwich_full %*% Psi_full`. The K = 1 case reproduces the
#' scalar `att_var_1` exactly. Built by `.simultaneous_cis_impl()`; the joint
#' covariance is not persisted on the fit.
#' @param Psi Numeric matrix, `p_sel x K`. Column `k` is the contrast vector
#'   that picks effect `k` out of the selected treatment-effect support. The
#'   caller is responsible for shaping `Psi` in the right space (theta-space
#'   for FETWFE, beta-space for the OLS family).
#' @param gram_inv Numeric matrix; the Gram inverse restricted to the selected
#'   treatment-effect features (from `getGramInv()`). Used in the non-cluster
#'   path.
#' @param sig_eps_sq Numeric scalar; idiosyncratic error variance.
#' @param N,T Integers; units and time periods.
#' @param se_type Character; `"default"` / `"conservative"` use the model-based
#'   form, `"cluster"` uses the sandwich form.
#' @param sandwich_full Numeric matrix or `NULL`; the full cluster-robust
#'   sandwich on the selected support (required when `se_type = "cluster"`).
#' @param treat_block_mask Logical vector or `NULL`; marks which selected
#'   columns are treatment-effect features (required when
#'   `se_type = "cluster"`), used to zero-pad `Psi` to the sandwich's full
#'   feature space.
#' @return A numeric K x K matrix. In the cluster path the diagonal is floored
#'   at zero through `.floor_cluster_quad_diag()`. Off-diagonals are untouched
#'   -- they can legitimately take either sign.
#' @keywords internal
#' @noRd
.assemble_joint_cov_var1 <- function(
	Psi,
	gram_inv,
	sig_eps_sq,
	N,
	T,
	se_type = "default",
	sandwich_full = NULL,
	treat_block_mask = NULL
) {
	K <- ncol(Psi)
	if (identical(se_type, "cluster")) {
		stopifnot(!is.null(sandwich_full))
		stopifnot(!is.null(treat_block_mask))
		stopifnot(sum(treat_block_mask) == nrow(Psi))
		Psi_full <- matrix(0, nrow = length(treat_block_mask), ncol = K)
		Psi_full[treat_block_mask, ] <- Psi
		# Floor diagonal entries at zero against floating-point drift (off-diagonals
		# can be either sign and are left as-is). The quadratic form is written
		# inside the floor call, not hoisted, so `tests/testthat/test-cluster_floor.R`
		# can verify it lexically.
		out <- .floor_cluster_quad_diag(
			t(Psi_full) %*% sandwich_full %*% Psi_full,
			"assemble_joint_cov_var1/Sigma_1"
		)
	} else {
		out <- sig_eps_sq * (t(Psi) %*% gram_inv %*% Psi) / (N * T)
	}
	out
}


#' @title K x K cohort-probability covariance block (Sigma_2)
#' @description
#' The K-effect generalization of the scalar `att_var_2` (`getSecondVarTermOLS`
#' / `getSecondVarTermDataApp`). Block `(k, l)` of the K x K output is
#' `T/(N*T) * theta_sel' J_k' Sigma_pi_hat J_l theta_sel`, where `J_k` is the
#' per-effect Jacobian (G x p_sel for FETWFE; G x G for the OLS family) built by
#' `.build_jacobian()`. The K = 1 case reproduces the scalar `att_var_2`.
#'
#' Per-effect Jacobians (each masked to its own valid cohort set in
#' `.simultaneous_cis_impl()`) are needed for `family = "event_study"`. A single
#' global `Sigma_pi_hat` suffices because the zero-rows of `J_k` for cohorts
#' outside effect `k`'s valid set zero out the relevant `Sigma_pi_hat` entries
#' automatically.
#' @param J_list Length-K list of per-effect Jacobian matrices (each G x p_sel
#'   for FETWFE, G x G for the OLS family).
#' @param theta_sel Numeric vector; the selected treatment-effect coefficient
#'   vector (theta-space for FETWFE, beta-space for the OLS family). Length
#'   matches `ncol(J_list[[k]])`.
#' @param Sigma_pi_hat Numeric matrix, G x G; the multinomial covariance of the
#'   cohort-count vector (from `.multinomial_cov(cohort_probs_overall[1:G])`).
#' @param N,T Integers; units and time periods.
#' @return A numeric K x K matrix. Diagonal entries are floored and diagnosed
#'   via `.floor_cohort_prob_var()` (site `assemble_joint_cov_var2/Sigma_2`);
#'   off-diagonals are untouched.
#' @keywords internal
#' @noRd
.assemble_joint_cov_var2 <- function(
	J_list,
	theta_sel,
	Sigma_pi_hat,
	N,
	T
) {
	K <- length(J_list)
	out <- matrix(0, K, K)
	for (k in seq_len(K)) {
		for (l in seq_len(K)) {
			out[k, l] <- T *
				as.numeric(
					t(theta_sel) %*%
						t(J_list[[k]]) %*%
						Sigma_pi_hat %*%
						J_list[[l]] %*%
						theta_sel
				) /
				(N * T)
		}
	}
	# The one cohort-probability site inside `.fit_band_for_family()`'s
	# `tryCatch(error = function(e) NULL)` region: routing through
	# `.floor_cohort_prob_var()` ensures classed conditions so a catastrophic
	# error is not swallowed into a pointwise band under a simultaneous header,
	# and this is the one site in the cohort-probability family where
	# `.SIMULTANEOUS_BAND_REMEDY_MSG` applies.
	diag(out) <- .floor_cohort_prob_var(
		diag(out),
		"assemble_joint_cov_var2/Sigma_2",
		remedy = .SIMULTANEOUS_BAND_REMEDY_MSG
	)
	out
}


#' @description
#' Computes the **Cohort Average Treatment Effect on the Treated**
#' \deqn{\tau_{\text{ATT},g}\;=\;\frac1{T-g+1}\sum_{t=g}^{T}\tau_{\text{ATT}}(g,t)}
#' for every treated cohort \(g\in\{1,\dots,G\}\).\cr
#' In the fused-parameterization used by the estimator, each
#' \(\tau_{\text{ATT}}(g,t)\) is a *row* of
#' \((D^{(2)}(\mathcal G))^{-1}\widehat\theta\).
#' Averaging those rows within a cohort produces a
#' **weight vector** \(\psi_g\) such that
#' \(\widehat{\tau}_{\text{ATT},g}=\psi_g^{\!\top}\widehat\theta\).
#' The function
#'
#' * constructs every \(\psi_g\) (via \code{getPsiGFused()})
#' * builds the Gram inverse
#'   \(\bigl((NT)^{-1}X_{\hat{\mathcal S}}^{\top}X_{\hat{\mathcal S}}\bigr)^{-1}\)
#'   for the *selected* treatment-effect columns
#' * returns point estimates, \(\sqrt{\widehat{\operatorname{Var}}}\) and
#'   Wald intervals
#'   \(\widehat{\tau}_{\text{ATT},g}\pm z_{1-\alpha/2}\,
#'     \widehat{\operatorname{SE}}(\widehat{\tau}_{\text{ATT},g})\).
#'
#' @param X_final Numeric matrix; the final design matrix, potentially
#'   transformed by `Omega_sqrt_inv` and the fusion transformation.
#' @param sel_feat_inds Integer vector OR `NULL`. Indices of all features
#'   selected by the penalized regression in the transformed space. Pass
#'   `NULL` for OLS callers (`etwfe()` / `twfeCovs()`) where no penalized
#'   selection occurred --- the unified function treats `NULL` as a sentinel
#'   for "use all features" and dispatches the OLS code path inside
#'   `getGramInv()` and `.assemble_cluster_robust_sandwich()`.
#' @param treat_inds Integer vector; indices in the original (untransformed)
#'   coefficient vector that correspond to the base treatment effects.
#' @param num_treats Integer; total number of base treatment effect parameters.
#' @param first_inds Integer vector; indices of the first treatment effect for
#'   each cohort within the block of `num_treats` treatment effect parameters.
#' @param sel_treat_inds_shifted Integer vector; indices of selected treatment
#'   effects within the `num_treats` block (shifted to start from 1). For OLS
#'   callers pass `seq_len(num_treats)`.
#' @param c_names Character vector; names of the `G` treated cohorts.
#' @param tes Numeric vector; estimated treatment effects in the original
#'   parameterization for all `num_treats` possible cohort-time combinations.
#' @param X_ints Numeric matrix; the design before the GLS and fusion
#'   transformations.
#' @param beta_hat Numeric vector; estimated coefficients of `X_ints`, without
#'   the intercept.
#' @param treat_int_inds Integer vector or `NULL`; columns of `X_ints` with the
#'   treatment-covariate interactions.
#' @param sig_eps_sq,sig_eps_c_sq Numeric scalars; variances of the idiosyncratic
#'   error term and of the unit random effects.
#' @param G Integer; total number of treated cohorts.
#' @param N Integer; total number of units.
#' @param T Integer; total number of time periods.
#' @param fused Logical; if `TRUE`, assumes fusion penalization was used and
#'   accumulates the `d_inv_treat_sel` block from the inverse fusion matrix
#'   for downstream variance-from-cohort-probabilities propagation. If
#'   `FALSE`, the unfused (OLS / BETWFE) path is taken: `psi_g` is computed by
#'   `getPsiGUnfused()` and no `d_inv_treat_sel` is returned.
#' @param calc_ses Logical; if `TRUE`, attempts to calculate standard errors.
#'   For OLS callers pass `TRUE` (the gram-matrix inverse is needed
#'   unconditionally for SEs).
#' @param include_selected Logical; if `TRUE`, appends a trailing `selected =
#'   cohort_tes != 0` column to `cohort_te_df`. The column is meaningful only
#'   when a bridge penalty produced the `tes` (FETWFE / BETWFE), so OLS
#'   callers (`etwfe()` / `twfeCovs()`) pass `FALSE` to suppress the column.
#' @param alpha Numeric scalar; significance level for confidence intervals
#'   (e.g., 0.05 for 95% CIs).
#' @param se_type Character; one of `"default"` (tight Gaussian variance under
#'   (Psi-IF), Theorem (c$'$)), `"conservative"` (Cauchy-Schwarz upper bound
#'   from Theorem (c) for non-(Psi-IF) propensity estimators), or `"cluster"`
#'   (experimental unit-clustered Liang-Zeger sandwich SE on the
#'   OLS-on-selected-support residuals). Default `"default"`. Note that
#'   `se_type` affects only the overall-ATT variance combination in
#'   `getTeResults2()` / `getTeResultsOLS()`; cohort-specific SEs computed
#'   here are governed by `se_type %in% c("default", "conservative")` (the
#'   model-based formula) vs `se_type = "cluster"` (the sandwich path).
#' @param y_final Numeric vector; the (fusion-then-)GLS-transformed response of
#'   length `N*T` (or `N*T + p` if a ridge augmentation was applied upstream).
#'   Required when `se_type = "cluster"` and `calc_ses = TRUE`; ignored
#'   otherwise.
#' @param fusion_structure Character; one of `"cohort"` (default) or
#'   `"event_study"`. Selects which built-in inverse treatment-effect fusion
#'   block is rebuilt for the variance slices (ignored when `d_inv_treat` is
#'   supplied).
#' @param d_inv_treat Optional `num_treats x num_treats` numeric matrix; the
#'   user-supplied already-inverted treatment-effect fusion block
#'   (`solve(fusion_matrix)`, #236). When non-`NULL` it overrides
#'   `fusion_structure` for the treatment block used in the variance path.
#'   Default `NULL`.
#' @return A list containing:
#'   \item{cohort_te_df}{Data frame (with S3 class `c("catt_df", "data.frame")`)
#'     with columns `cohort`, `estimate`, `se`, `ci_low`, `ci_high`, and a
#'     `p_value` column (two-sided `2 * pnorm(-|estimate / se|)`, `NA` when
#'     `se` is zero or `NA`). When `include_selected = TRUE`, an additional
#'     trailing `selected` logical column is appended (`TRUE` when the
#'     bridge penalty left the cohort's `estimate` nonzero). The
#'     `catt_df` S3 class makes `[[` / `$` / `[` access on the
#'     pre-1.11.0 Title-Case column names `stop()` with a migration message
#'     pointing to the new name.}
#'   \item{cohort_tes}{Named numeric vector of estimated ATTs for each cohort.}
#'   \item{cohort_te_ses}{Numeric vector of standard errors for cohort ATTs
#'     (named; `NA_real_` entries when standard errors are not computed).}
#'   \item{psi_mat}{Matrix used in SE calculation for overall ATT.}
#'   \item{gram_inv}{(Potentially NA) Inverse of the Gram matrix for selected
#'     features, used in SE calculation.}
#'   \item{d_inv_treat_sel}{(If `fused=TRUE`) Relevant block of the inverse
#'     fusion matrix for selected treatment effects.}
#'   \item{calc_ses}{Logical, indicating if SEs were actually calculated.}
#'   \item{sandwich_full}{(`se_type = "cluster"` only.) The full cluster-robust
#'     sandwich variance on the selected support, reusable downstream by
#'     `getTeResults2()` / `getTeResultsOLS()` so the same matrix backs both
#'     cohort and overall ATT SEs.}
#'   \item{treat_block_mask}{(`se_type = "cluster"` only.) Logical vector of
#'     length `length(sel_feat_inds)` (or `ncol(X_final)` when
#'     `sel_feat_inds = NULL`) marking which selected columns correspond to
#'     treatment-effect features; used to zero-pad `psi_g` / `psi_att`
#'     against `sandwich_full`.}
#'   \item{mean_if}{Matrix from `.treat_coef_mean_if()`, or `NULL` when standard
#'     errors are not computed.}
#' @details The finite-sample variance estimator is
#' \deqn{\widehat{\operatorname{Var}}(\widehat{\tau}_{\text{ATT},g})
#'       =\frac{\sigma^{2}}{NT}\;
#'         \psi_g^{\!\top}\,
#'         \widehat G^{-1}\psi_g + \lVert M \psi_g \rVert_2^2 ,}
#' where \(\widehat G^{-1}\) is the Gram inverse restricted to the selected
#' treatment-effect features and \(M\) is `mean_if`, whose term accounts for the
#' estimated covariate means of the cohorts (Eq. `v.mu.est.def`). When
#' `calc_ses = TRUE` and `fused = TRUE`, also
#' accumulates `d_inv_treat_sel` (all rows, selected columns of
#' \(D^{(2)}(\mathcal G)^{-1}\)) for \code{getSecondVarTermDataApp()}.
#' @seealso \code{getPsiGFused()}, \code{getTeResults2()}
#' @keywords internal
#' @noRd
getCohortATTsFinal <- function(
	X_final,
	sel_feat_inds,
	treat_inds,
	num_treats,
	first_inds,
	sel_treat_inds_shifted,
	c_names,
	tes,
	X_ints,
	beta_hat,
	treat_int_inds,
	sig_eps_sq,
	sig_eps_c_sq,
	G,
	N,
	T,
	fused,
	calc_ses,
	include_selected,
	alpha = 0.05,
	se_type = "default",
	y_final = NULL,
	fusion_structure = "cohort",
	d_inv_treat = NULL
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)

	stopifnot(max(sel_treat_inds_shifted) <= num_treats)
	stopifnot(min(sel_treat_inds_shifted) >= 1)
	stopifnot(length(tes) == num_treats)
	stopifnot(all(!is.na(tes)))

	stopifnot(nrow(X_final) == N * T)

	# Translate OLS-caller `sel_feat_inds = NULL` to the `NA` "all features"
	# sentinel `getGramInv()` expects (`.recompute_gram_and_sandwich()` maps
	# `NA` back to `NULL` for the cluster sandwich).
	gram_sel_feat <- if (is.null(sel_feat_inds)) NA else sel_feat_inds
	gram_sel_treat <- if (is.null(sel_feat_inds)) NA else sel_treat_inds_shifted

	# Cluster-robust sandwich is computed once here and reused for the overall
	# ATT in getTeResults2() / getTeResultsOLS().
	sandwich_full <- NULL
	treat_block_mask <- NULL
	mean_if <- NULL
	if (calc_ses) {
		if (identical(se_type, "cluster")) {
			stopifnot(!is.null(y_final))
			stopifnot(length(y_final) >= N * T)
		}
		# Fit-time degrades on a singular Gram (`calc_ses -> FALSE`).
		scaffold <- .recompute_gram_and_sandwich(
			X_final = X_final,
			y_final = y_final,
			N = N,
			T = T,
			treat_inds = treat_inds,
			num_treats = num_treats,
			sel_feat_inds = gram_sel_feat,
			sel_treat_inds_shifted = gram_sel_treat,
			se_type = se_type,
			on_singular = "degrade"
		)
		gram_inv <- scaffold$gram_inv
		calc_ses <- scaffold$calc_ses
		if (calc_ses) {
			mean_if <- .treat_coef_mean_if(
				X_ints = X_ints,
				X_final = X_final,
				beta_hat = beta_hat,
				treat_inds = treat_inds,
				treat_int_inds = treat_int_inds,
				sel_feat_inds = sel_feat_inds,
				sig_eps_sq = sig_eps_sq,
				sig_eps_c_sq = sig_eps_c_sq,
				N = N,
				T = T,
				G = G
			)
		}
		sandwich_full <- scaffold$sandwich_full
		treat_block_mask <- scaffold$treat_block_mask
		if (identical(se_type, "cluster") && calc_ses) {
			# OLS-caller mask spans ncol(X_final); bridge mask spans length(sel_feat_inds).
			expected_mask_len <- if (is.null(sel_feat_inds)) {
				ncol(X_final)
			} else {
				length(sel_feat_inds)
			}
			stopifnot(length(treat_block_mask) == expected_mask_len)
			stopifnot(sum(treat_block_mask) == length(sel_treat_inds_shifted))
		}
	} else {
		gram_inv <- NA
	}

	if (fused) {
		d_inv_treat <- .gen_inv_treat_block(
			num_treats,
			first_inds,
			G,
			fusion_structure,
			d_inv_treat = d_inv_treat
		)

		d_inv_treat_sel <- matrix(
			0,
			nrow = 0,
			ncol = length(sel_treat_inds_shifted)
		)
	}

	cohort_tes <- rep(as.numeric(NA), G)
	cohort_te_ses <- rep(as.numeric(NA), G)

	psi_mat <- matrix(0, length(sel_treat_inds_shifted), G)

	# Order-invariant (#258): `g = 1:G` defines the row order of `catt_df`,
	# which `.apply_simultaneous_catt_band()` positionally row-binds against
	# `.build_psi_tes_for_family(family = "cohort")`.
	for (g in 1:G) {
		inds_g <- .cohort_block_inds(g, G, first_inds, num_treats)
		first_ind_g <- inds_g[1]
		last_ind_g <- inds_g[length(inds_g)]

		stopifnot(last_ind_g >= first_ind_g)
		stopifnot(all(first_ind_g:last_ind_g %in% 1:num_treats))

		cohort_tes[g] <- mean(tes[first_ind_g:last_ind_g])

		if (calc_ses) {
			if (fused) {
				res_g <- getPsiGFused(
					first_ind_g,
					last_ind_g,
					sel_treat_inds_shifted,
					d_inv_treat
				)

				psi_g <- res_g$psi_g

				stopifnot(
					nrow(res_g$d_inv_treat_sel) ==
						last_ind_g -
							first_ind_g +
							1
				)
				stopifnot(
					ncol(res_g$d_inv_treat_sel) ==
						length(sel_treat_inds_shifted)
				)

				stopifnot(is.matrix(res_g$d_inv_treat_sel))

				d_inv_treat_sel <- rbind(d_inv_treat_sel, res_g$d_inv_treat_sel)

				if (nrow(d_inv_treat_sel) != last_ind_g) {
					err_mes <- paste(
						"nrow(d_inv_treat_sel) == last_ind_g is not TRUE. ",
						"nrow(d_inv_treat_sel): ",
						nrow(d_inv_treat_sel),
						". num_treats: ",
						num_treats,
						". G: ",
						G,
						". first_inds: ",
						paste(first_inds, collapse = ", "),
						". g: ",
						g,
						". first_ind_g: ",
						first_ind_g,
						". last_ind_g: ",
						last_ind_g,
						". nrow(res_g$d_inv_treat_sel):",
						nrow(res_g$d_inv_treat_sel)
					)
					stop(err_mes)
				}

				rm(res_g)
			} else {
				psi_g <- getPsiGUnfused(
					first_ind_g,
					last_ind_g,
					sel_treat_inds_shifted
				)
			}

			stopifnot(length(psi_g) == length(sel_treat_inds_shifted))

			psi_mat[, g] <- psi_g
			var_3 <- .cohort_mean_var(mean_if, psi_g)

			if (identical(se_type, "cluster")) {
				# Use `length(treat_block_mask)`, not `length(sel_feat_inds)`:
				# OLS callers pass `sel_feat_inds = NULL` (`length(NULL) == 0`),
				# whereas `treat_block_mask` spans `ncol(X_final)` for OLS and
				# `length(sel_feat_inds)` for bridge callers.
				psi_g_full <- numeric(length(treat_block_mask))
				psi_g_full[treat_block_mask] <- psi_g
				# Floor and diagnose the cluster-sandwich quadratic form;
				# see `.compute_att_var1()`.
				var_1 <- .floor_cluster_quad(
					as.numeric(
						t(psi_g_full) %*%
							sandwich_full %*%
							psi_g_full
					),
					"getCohortATTsFinal/cohort_te_se"
				)
			} else {
				var_1 <- .floor_variance_diag(
					sig_eps_sq *
						as.numeric(
							t(psi_g) %*%
								gram_inv %*%
								psi_g
						) /
						(N * T),
					"getCohortATTsFinal/cohort_te_se_model"
				)
			}
			cohort_te_ses[g] <- sqrt(var_1 + var_3)
		}
	}

	if (fused & calc_ses) {
		if (nrow(d_inv_treat_sel) != num_treats) {
			err_mes <- paste(
				"nrow(d_inv_treat_sel) == num_treats is not TRUE. ",
				"nrow(d_inv_treat_sel): ",
				nrow(d_inv_treat_sel),
				". num_treats: ",
				num_treats,
				". G: ",
				G,
				". first_inds: ",
				paste(first_inds, collapse = ", "),
				"."
			)
			stop(err_mes)
		}
	}

	stopifnot(length(c_names) == G)
	stopifnot(length(cohort_tes) == G)

	if (calc_ses & all(!is.na(gram_inv))) {
		stopifnot(length(cohort_te_ses) == G)

		bounds <- .wald_ci_bounds(cohort_tes, cohort_te_ses, alpha)
		cohort_te_df <- data.frame(
			c_names,
			cohort_tes,
			cohort_te_ses,
			bounds$ci_low,
			bounds$ci_high,
			.compute_p_values(cohort_tes, cohort_te_ses)
		)
	} else {
		# NA_real_, not NA: same column types as the SE branch above (#505).
		cohort_te_df <- data.frame(
			c_names,
			cohort_tes,
			rep(NA_real_, G),
			rep(NA_real_, G),
			rep(NA_real_, G),
			rep(NA_real_, G)
		)
	}

	names(cohort_tes) <- c_names
	names(cohort_te_ses) <- c_names

	colnames(cohort_te_df) <- c(
		"cohort",
		"estimate",
		"se",
		"ci_low",
		"ci_high",
		"p_value"
	)

	# Appended via `$<-` after `colnames()` sets the 6 unconditional names;
	# suppressed for OLS callers (`include_selected = FALSE`).
	if (include_selected) {
		cohort_te_df$selected <- cohort_tes != 0
	}

	# `catt_df` class catches Title-Case column accesses from versions <= 1.10.0
	# (`R/catt_df_class.R`).
	class(cohort_te_df) <- c("catt_df", "data.frame")

	if (fused) {
		stopifnot(is.matrix(d_inv_treat_sel))
		ret <- list(
			cohort_te_df = cohort_te_df,
			cohort_tes = cohort_tes,
			cohort_te_ses = cohort_te_ses,
			psi_mat = psi_mat,
			gram_inv = gram_inv,
			d_inv_treat_sel = d_inv_treat_sel,
			calc_ses = calc_ses,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask,
			mean_if = mean_if
		)
	} else {
		ret <- list(
			cohort_te_df = cohort_te_df,
			cohort_tes = cohort_tes,
			cohort_te_ses = cohort_te_ses,
			psi_mat = psi_mat,
			gram_inv = gram_inv,
			calc_ses = calc_ses,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask,
			mean_if = mean_if
		)
	}
	return(ret)
}
