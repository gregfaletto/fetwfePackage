#' @title Check Inputs for `etwfe` / `twfeCovs`
#' @description Validates shared estimator inputs via
#'   `.collect_etwfe_input_violations()`, stopping with a single multi-line
#'   `"Invalid inputs:"` message listing all violations (deliberately
#'   caller-agnostic so error text stays byte-identical across `fetwfe`,
#'   `etwfe`, `betwfe`, and `twfeCovs`).
#' @param pdata Panel data frame.
#' @param time_var,unit_var,treatment,response Character column names.
#' @param covs Character vector of covariate names (default `c()`).
#' @param indep_counts Integer vector or `NA`.
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components or `NA`.
#' @param verbose,add_ridge Logical flags (default `FALSE`).
#' @param alpha Numeric significance level (default `0.05`).
#' @return List with coerced `pdata` and `indep_count_data_available`.
#' @keywords internal
#' @noRd
checkEtwfeInputs <- function(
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
	add_ridge = FALSE
) {
	res <- .collect_etwfe_input_violations(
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
		add_ridge = add_ridge
	)
	if (length(res$violations) > 0) {
		stop(.format_input_violations(res$violations), call. = FALSE)
	}
	list(
		pdata = res$pdata,
		indep_count_data_available = res$indep_count_data_available
	)
}

#' Shared OLS estimator core for etwfe() and twfeCovs()
#'
#' @description
#' Core GLS/OLS estimation shared by `etwfe()` (`is_twfe_covs = FALSE`: full
#' ETWFE design) and `twfeCovs()` (`is_twfe_covs = TRUE`: collapsed one-effect-
#' per-cohort design without covariate interactions). Fits `lm(y ~ . + 0, df)` on
#' the untransformed GLS-weighted design (`X_mod = X_ints`) and computes CATTs
#' via `getCohortATTsFinal()` and overall ATT via `getTeResultsOLS()`.
#'
#' @param X_ints,y Design matrix and centered response from `prepXints()`.
#' @param in_sample_counts Named integer vector of cohort counts
#'   (`"Never_treated"` first).
#' @param N,T,d,p,num_treats Integers; panel and design dimensions.
#' @param first_inds Starting column indices per cohort inside the treatment
#'   block.
#' @param indep_counts Optional independent-sample cohort counts (`NA` default).
#' @param sig_eps_sq,sig_eps_c_sq Optional known variances (`NA` = estimate).
#' @param verbose,add_ridge Logical flags (default `FALSE`).
#' @param alpha Numeric CI significance level (default `0.05`).
#' @param se_type Character; `"default"` (tight Gaussian under (Psi-IF)),
#'   `"conservative"` (Cauchy-Schwarz bound, Theorem 6.4(c)), or `"cluster"`
#'   (unit-clustered Liang-Zeger sandwich SE).
#' @param is_twfe_covs Logical (default `FALSE`); selects full ETWFE vs
#'   collapsed `twfeCovs` basis.
#'
#' @return Estimation result list (`in_sample_att_*`, `indep_att_*`, `catt_*`,
#'   `beta_hat`, `treat_inds`, `treat_int_inds`, `*cohort_probs*`, `sig_eps_*`,
#'   `X_ints`, `y`, `X_final`, `y_final`, `N`, `T`, `G`, `d`, `p`, `calc_ses`).
#' @keywords internal
#' @noRd
.ols_estimator_core <- function(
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
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE,
	se_type = "default",
	is_twfe_covs = FALSE
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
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

	stopifnot(length(c_names) == G)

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
		is_fetwfe = FALSE,
		is_twfe_covs = is_twfe_covs
	)

	X_final_scaled <- res$X_final_scaled
	y_final <- res$y_final
	scale_scale <- res$scale_scale
	cohort_probs <- res$cohort_probs
	cohort_probs_overall <- res$cohort_probs_overall
	indep_cohort_probs <- res$indep_cohort_probs
	indep_cohort_probs_overall <- res$indep_cohort_probs_overall
	X_final <- res$X_final
	lambda_ridge <- res$lambda_ridge
	sig_eps_sq <- res$sig_eps_sq
	sig_eps_c_sq <- res$sig_eps_c_sq
	twfe_covs_treat_inds <- res$twfe_covs_treat_inds

	rm(res)

	# Single-sourced width of the (possibly collapsed) design.
	p_eff <- ncol(X_final)

	# Leave passed-in `first_inds` (pre-collapse offsets) untouched.
	if (is_twfe_covs) {
		# Single source of truth from `.collapse_design_for_twfe_covs()`.
		treat_inds <- twfe_covs_treat_inds
		treat_int_inds <- c()
		num_treats_eff <- G
		first_inds_basis <- 1:G
	} else {
		num_treats_eff <- num_treats
		first_inds_basis <- first_inds
		ti <- .compute_treat_inds(
			G = G,
			T = T,
			d = d,
			num_treats = num_treats,
			p = p
		)
		treat_inds <- ti$treat_inds
		treat_int_inds <- ti$treat_int_inds
	}

	stopifnot(length(treat_inds) == num_treats_eff)

	df <- data.frame(y = y_final, X_final_scaled)

	stopifnot(all(!is.na(df)))
	stopifnot("y" %in% colnames(df))
	stopifnot(ncol(df) == p_eff + 1)

	# Response already centered; no intercept needed
	fit <- lm(y ~ . + 0, df)

	# With `ncol(df) == p_eff + 1` above, guards against silent recycling in
	# `coef(fit) / scale_scale`.
	stopifnot(length(scale_scale) == p_eff)

	beta_hat_slopes <- coef(fit) / scale_scale

	stopifnot(length(beta_hat_slopes) == p_eff)
	# Rank-deficient design (perfectly collinear covariates or singular design):
	# `lm()` returns NA for aliased columns (positional, so not named).
	# Small-cohort rank issues are caught earlier by
	# `.check_cohort_rank_for_ols()` for `etwfe()`; this covers all other causes
	# for both estimators.
	if (anyNA(beta_hat_slopes)) {
		stop(
			"The design matrix is rank-deficient: the ordinary-least-squares fit ",
			"could not identify ",
			sum(is.na(beta_hat_slopes)),
			" coefficient(s) (aliased columns receive NA estimates). This happens ",
			"when covariates are perfectly collinear or the design is otherwise ",
			"singular; standard errors are unavailable. Drop the redundant ",
			"covariate(s), or set `add_ridge = TRUE` to estimate treatment effects ",
			"with a small amount of ridge regularization.",
			call. = FALSE
		)
	}

	# Elastic-net rescaling for ridge regularization.
	unshrink <- .ridge_unshrink_factor(add_ridge, lambda_ridge, N, T)
	if (unshrink != 1) {
		beta_hat_slopes <- beta_hat_slopes * unshrink
		stopifnot(all(!is.na(beta_hat_slopes)))
	}

	tes <- beta_hat_slopes[treat_inds]

	stopifnot(all(!is.na(tes)))

	stopifnot(length(tes) == num_treats_eff)

	stopifnot(length(first_inds_basis) == G)
	stopifnot(max(first_inds_basis) <= num_treats_eff)

	res <- getCohortATTsFinal(
		X_final = X_final,
		sel_feat_inds = NULL,
		treat_inds = treat_inds,
		num_treats = num_treats_eff,
		first_inds = first_inds_basis,
		sel_treat_inds_shifted = seq_len(num_treats_eff),
		c_names = c_names,
		tes = tes,
		X_ints = X_ints,
		beta_hat = beta_hat_slopes,
		treat_int_inds = treat_int_inds,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		G = G,
		N = N,
		T = T,
		fused = FALSE,
		calc_ses = TRUE,
		include_selected = FALSE,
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
	mean_if <- res$mean_if

	rm(res)

	stopifnot(nrow(psi_mat) == num_treats_eff)
	stopifnot(ncol(psi_mat) == G)

	stopifnot(length(tes) == num_treats_eff)
	stopifnot(nrow(psi_mat) == length(tes))

	att_pair <- .compute_att_pair(
		te_fn_name = "getTeResultsOLS",
		base_args = list(
			sig_eps_sq = sig_eps_sq,
			N = N,
			T = T,
			G = G,
			num_treats = num_treats_eff,
			cohort_tes = cohort_tes,
			psi_mat = psi_mat,
			gram_inv = gram_inv,
			tes = tes,
			calc_ses = calc_ses,
			se_type = se_type,
			sandwich_full = sandwich_full,
			treat_block_mask = treat_block_mask,
			mean_if = mean_if
		),
		in_sample_probs = list(
			cohort_probs = cohort_probs,
			cohort_probs_overall = cohort_probs_overall
		),
		indep_probs_args = list(
			cohort_probs = indep_cohort_probs,
			cohort_probs_overall = indep_cohort_probs_overall
		),
		indep_count_data_available = indep_count_data_available
	)

	in_sample_att_hat <- att_pair$in_sample_att_hat
	in_sample_att_se <- att_pair$in_sample_att_se
	in_sample_att_se_no_prob <- att_pair$in_sample_att_se_no_prob
	in_sample_att_var_1 <- att_pair$in_sample_att_var_1
	in_sample_att_var_2 <- att_pair$in_sample_att_var_2
	in_sample_att_var_3 <- att_pair$in_sample_att_var_3
	indep_att_hat <- att_pair$indep_att_hat
	indep_att_se <- att_pair$indep_att_se
	indep_att_var_1 <- att_pair$indep_att_var_1
	indep_att_var_2 <- att_pair$indep_att_var_2
	indep_att_var_3 <- att_pair$indep_att_var_3

	return(list(
		in_sample_att_hat = in_sample_att_hat,
		in_sample_att_se = in_sample_att_se,
		in_sample_att_se_no_prob = in_sample_att_se_no_prob,
		in_sample_att_var_1 = in_sample_att_var_1,
		in_sample_att_var_2 = in_sample_att_var_2,
		in_sample_att_var_3 = in_sample_att_var_3,
		indep_att_hat = indep_att_hat,
		indep_att_se = indep_att_se,
		indep_att_var_1 = indep_att_var_1,
		indep_att_var_2 = indep_att_var_2,
		indep_att_var_3 = indep_att_var_3,
		catt_hats = cohort_tes,
		catt_ses = cohort_te_ses,
		catt_df = cohort_te_df,
		beta_hat = beta_hat_slopes,
		treat_inds = treat_inds,
		treat_int_inds = treat_int_inds,
		cohort_probs = cohort_probs,
		indep_cohort_probs = indep_cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		indep_cohort_probs_overall = indep_cohort_probs_overall,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		X_ints = X_ints,
		y = y,
		X_final = X_final,
		y_final = y_final,
		N = N,
		T = T,
		G = G,
		d = d,
		p = p_eff,
		calc_ses = calc_ses
	))
}


#' ETWFE OLS estimator core (thin wrapper over `.ols_estimator_core()`)
#'
#' Forwards to `.ols_estimator_core()` with the full ETWFE treatment basis
#' (`is_twfe_covs = FALSE`). Retained as a named function because `etwfe()`
#' passes it as `core_fn` to `.assemble_ols_estimator()`.
#' @keywords internal
#' @noRd
etwfe_core <- function(...) {
	.ols_estimator_core(..., is_twfe_covs = FALSE)
}
