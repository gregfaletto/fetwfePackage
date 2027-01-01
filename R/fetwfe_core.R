#' @title Check Inputs for `fetwfe` and `betwfe`
#' @description Validates shared inputs via `.collect_etwfe_input_violations()`
#'   and appends bridge-penalty checks (`lambda.max`, `lambda.min`, `nlambda`,
#'   `q`, `lambda_selection`, `cv_folds`, `cv_seed`) before stopping with a
#'   single multi-line `"Invalid inputs:"` message (shared UX with
#'   `checkEtwfeInputs()` so when the only failing arg is etwfe-shared,
#'   messages stay byte-identical across all four estimators, and bridge
#'   failures match between `fetwfe()` and `betwfe()`).
#' @param pdata Panel data frame.
#' @param time_var,unit_var,treatment,response Character column names.
#' @param covs Character vector of covariate names (default `c()`).
#' @param indep_counts Integer vector or `NA`.
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components or `NA`.
#' @param lambda.max Positive finite numeric largest penalty or `NA`.
#' @param lambda.min Numeric ratio of smallest to largest penalty in `[0, 1)` or
#'   `NA`.
#' @param nlambda Positive integer grid length in `[1, .Machine$integer.max]`
#'   (default `100L`).
#' @param q Numeric `L_q` penalty exponent in `(0, 1]` (default `0.5`).
#' @param verbose,add_ridge Logical flags (default `FALSE`).
#' @param alpha Numeric CI significance level (default `0.05`).
#' @param lambda_selection Character; `"cv"` (default) or `"bic"`.
#' @param cv_folds Integer `>= 2` (default `10L`).
#' @param cv_seed Integer within `+/- .Machine$integer.max` or `NULL`.
#' @return List with coerced `pdata` and `indep_count_data_available`.
#' @keywords internal
#' @noRd
checkFetwfeInputs <- function(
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
	nlambda = 100L,
	q = 0.5,
	verbose = FALSE,
	alpha = 0.05,
	add_ridge = FALSE,
	lambda_selection = "cv",
	cv_folds = 10L,
	cv_seed = NULL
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
	violations <- res$violations
	pdata <- res$pdata
	indep_count_data_available <- res$indep_count_data_available

	is_default_na <- function(x) {
		(is.logical(x) || is.numeric(x)) &&
			length(x) == 1L &&
			is.na(x) &&
			!is.nan(x)
	}

	# --- lambda.max ------------------------------------------------------
	if (!is_default_na(lambda.max)) {
		if (!(is.numeric(lambda.max) || is.integer(lambda.max))) {
			violations <- c(
				violations,
				sprintf(
					"lambda.max must be numeric or integer; got %s",
					paste(class(lambda.max), collapse = "/")
				)
			)
		} else if (length(lambda.max) != 1L) {
			violations <- c(
				violations,
				sprintf(
					"lambda.max must be a single value; got length %d",
					length(lambda.max)
				)
			)
		} else if (!is.finite(lambda.max)) {
			violations <- c(
				violations,
				sprintf(
					"lambda.max must be finite; got %s",
					format(lambda.max)
				)
			)
		} else if (!(lambda.max > 0)) {
			violations <- c(
				violations,
				sprintf(
					"lambda.max must be > 0; got %s",
					format(lambda.max)
				)
			)
		}
	}

	# --- lambda.min ------------------------------------------------------
	lambda_min_valid <- FALSE
	if (!is_default_na(lambda.min)) {
		if (!(is.numeric(lambda.min) || is.integer(lambda.min))) {
			violations <- c(
				violations,
				sprintf(
					"lambda.min must be numeric or integer; got %s",
					paste(class(lambda.min), collapse = "/")
				)
			)
		} else if (length(lambda.min) != 1L) {
			violations <- c(
				violations,
				sprintf(
					"lambda.min must be a single value; got length %d",
					length(lambda.min)
				)
			)
		} else if (!is.nan(lambda.min) && lambda.min < 0) {
			violations <- c(
				violations,
				sprintf(
					"lambda.min must be >= 0; got %s",
					format(lambda.min)
				)
			)
		} else if (!is.finite(lambda.min) || lambda.min >= 1) {
			violations <- c(
				violations,
				sprintf(
					"lambda.min is the ratio of the smallest to largest penalty and must be in [0, 1); got %s",
					format(lambda.min)
				)
			)
		} else {
			lambda_min_valid <- TRUE
		}
	}

	# --- nlambda ---------------------------------------------------------
	nlambda_valid <- FALSE
	if (
		!(is.numeric(nlambda) || is.integer(nlambda)) ||
			length(nlambda) != 1L
	) {
		violations <- c(
			violations,
			sprintf(
				"nlambda must be a single integer; got %s (length %d)",
				paste(class(nlambda), collapse = "/"),
				length(nlambda)
			)
		)
	} else if (
		!is.finite(nlambda) || nlambda < 1 || nlambda != round(nlambda)
	) {
		violations <- c(
			violations,
			sprintf(
				"nlambda must be an integer >= 1; got %s",
				if (is.finite(nlambda)) {
					sprintf("%.15g", as.double(nlambda))
				} else {
					format(nlambda)
				}
			)
		)
	} else if (.exceeds_integer_max(nlambda)) {
		violations <- c(
			violations,
			sprintf("nlambda %s", .format_int_max_range(nlambda))
		)
	} else {
		nlambda_valid <- TRUE
	}

	if (nlambda_valid && lambda_min_valid && nlambda == 1 && lambda.min == 0) {
		violations <- c(
			violations,
			"lambda.min cannot be 0 when nlambda is 1 (a single-penalty grid must have a positive penalty)"
		)
	}

	# --- q ---------------------------------------------------------------
	if (!(is.numeric(q) || is.integer(q)) || length(q) != 1) {
		violations <- c(
			violations,
			sprintf(
				"q must be a single numeric; got %s (length %d)",
				paste(class(q), collapse = "/"),
				length(q)
			)
		)
	} else if (!is.finite(q) || q <= 0) {
		violations <- c(
			violations,
			sprintf(
				"q must be in (0, 1]; got %s",
				sprintf("%.15g", as.double(q))
			)
		)
	} else if (q > 1) {
		q_dbl <- as.double(q)
		q_str <- sprintf("%.15g", q_dbl)
		if (q_str == "1") {
			q_str <- sprintf("%.17g", q_dbl)
		}
		violations <- c(
			violations,
			sprintf(
				"q must be in (0, 1]; got %s (q > 1 is not currently supported)",
				q_str
			)
		)
	}

	# --- lambda_selection ------------------------------------------------
	if (
		!is.character(lambda_selection) ||
			length(lambda_selection) != 1 ||
			!(lambda_selection %in% c("cv", "bic"))
	) {
		violations <- c(
			violations,
			sprintf(
				"lambda_selection must be a single character, either \"cv\" or \"bic\"; got %s",
				format(lambda_selection)
			)
		)
	}

	# --- cv_folds --------------------------------------------------------
	if (
		!(is.numeric(cv_folds) || is.integer(cv_folds)) ||
			length(cv_folds) != 1
	) {
		violations <- c(
			violations,
			sprintf(
				"cv_folds must be a single integer; got %s (length %d)",
				paste(class(cv_folds), collapse = "/"),
				length(cv_folds)
			)
		)
	} else if (
		!is.finite(cv_folds) || cv_folds < 2 || cv_folds != round(cv_folds)
	) {
		violations <- c(
			violations,
			sprintf(
				"cv_folds must be an integer >= 2; got %s",
				format(cv_folds)
			)
		)
	}

	# --- cv_seed ---------------------------------------------------------
	if (!is.null(cv_seed)) {
		if (
			!(is.numeric(cv_seed) || is.integer(cv_seed)) ||
				length(cv_seed) != 1
		) {
			violations <- c(
				violations,
				sprintf(
					"cv_seed must be NULL or a single integer; got %s (length %d)",
					paste(class(cv_seed), collapse = "/"),
					length(cv_seed)
				)
			)
		} else if (!is.finite(cv_seed) || cv_seed != round(cv_seed)) {
			violations <- c(
				violations,
				sprintf(
					"cv_seed must be an integer (or NULL); got %s",
					format(cv_seed)
				)
			)
		} else if (.exceeds_integer_max(cv_seed)) {
			# Deliberate asymmetry with getBetaCV(): reject out-of-range user
			# input here alongside other bad args, whereas getBetaCV() clips
			# the package-computed `N * T` default with a warning. No trailing
			# period to match sibling violation strings.
			violations <- c(
				violations,
				sprintf("cv_seed %s", .format_int_max_range(cv_seed))
			)
		}
	}

	if (length(violations) > 0) {
		stop(.format_input_violations(violations), call. = FALSE)
	}
	list(
		pdata = pdata,
		indep_count_data_available = indep_count_data_available
	)
}


#' Core Estimation Logic for Fused Extended Two-Way Fixed Effects
#'
#' @description
#' Core FETWFE pipeline: transforms `X_ints` (`transformXintImproved()`),
#' prepares GLS/ridge/cohort inputs (`prep_for_etwfe_regression()`), selects
#' bridge slopes (`.dispatch_bridge_selection()`), untransforms
#' (`untransformCoefImproved()`), and computes CATTs and overall ATT.
#'
#' @param X_ints,y Design matrix and centered response from `prepXints()`.
#' @param in_sample_counts Named integer vector of cohort counts
#'   (`"Never_treated"` first).
#' @param N,T,d,p,num_treats Integers; panel and design dimensions.
#' @param first_inds Starting column indices per cohort inside the treatment
#'   block.
#' @param indep_counts Optional independent-sample cohort counts (`NA` default).
#' @param sig_eps_sq,sig_eps_c_sq Optional known variances (default `NA`).
#' @param lambda.max,lambda.min Optional largest penalty (`NA` = automatic) and
#'   smallest-to-largest penalty ratio in `[0, 1)` (`NA` = noise-anchored
#'   default on `n > p`, solver baseline on `n <= p`).
#' @param nlambda Integer grid length (default `100`; scaled up to `200` on
#'   `n > p` when `lambda.min` and `lambda.max` are `NA` and noise-anchoring
#'   widens the grid).
#' @param q Numeric `L_q` penalty exponent (see [fetwfe()]).
#' @param verbose,add_ridge Logical flags (default `FALSE`).
#' @param alpha Numeric CI significance level (default `0.05`).
#' @param se_type Character; `"default"` (tight Gaussian under (Psi-IF),
#'   Theorem (c$'$)), `"conservative"` (Cauchy-Schwarz bound, Theorem (c)), or
#'   `"cluster"` (unit-clustered Liang-Zeger sandwich SE on selected support).
#' @param lambda_selection Character; `"cv"` (default) or `"bic"`.
#' @param cv_folds Integer CV folds (default `10L`).
#' @param cv_seed Integer or `NULL` seed for CV folds.
#' @param fusion_structure Character; `"cohort"` (default) or `"event_study"`.
#' @param d_inv_treat Optional `num_treats x num_treats` inverted user
#'   `fusion_matrix` (`solve(fusion_matrix)`), overriding `fusion_structure`.
#' @param gls Logical (default `TRUE`); if `FALSE`, skip GLS/variance estimation
#'   (see `gls` in `?fetwfe`).
#'
#' @return Estimation result list (`in_sample_att_*`, `indep_att_*`, `catt_*`,
#'   `theta_hat` with intercept, `beta_hat` slopes, `treat_inds`,
#'   `treat_int_inds`, `*cohort_probs*`, `sig_eps_*`, `lambda.*` /
#'   `lambda_star*` (units: see `.dispatch_bridge_selection()`), `X_ints`, `y`,
#'   `X_final`, `y_final`, `N`, `T`, `G`, `d`, `p`, `calc_ses`, `cv_seed_used`).
#' @keywords internal
#' @noRd
fetwfe_core <- function(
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
	cv_seed = NULL,
	fusion_structure = "cohort",
	d_inv_treat = NULL,
	gls = TRUE
) {
	se_type <- match.arg(
		se_type,
		c("default", "conservative", "cluster")
	)
	lambda_selection <- match.arg(lambda_selection, c("cv", "bic"))
	fusion_structure <- match.arg(
		fusion_structure,
		c("cohort", "event_study")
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

	if (verbose) {
		message("Transforming matrix...")
	}

	X_mod <- transformXintImproved(
		X_int = X_ints,
		N = N,
		T = T,
		G = G,
		d = d,
		num_treats = num_treats,
		first_inds = first_inds,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat
	)

	res <- prep_for_etwfe_regression(
		verbose = verbose,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		y = y,
		X_ints = X_ints,
		X_mod = X_mod,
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
		is_fetwfe = TRUE,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat,
		gls = gls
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
		X_mod_bic = X_mod,
		y_bic = y,
		scale_center = scale_center,
		scale_scale = scale_scale,
		verbose = verbose,
		sig_eps_sq = sig_eps_sq
	)
	theta_hat <- bridge_sel$theta_hat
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

	# `model_size` excludes the intercept, so 0 means intercept-only.
	if (lambda_star_model_size == 0 && all(theta_hat[2:(p + 1)] == 0)) {
		return(.build_selected_out_result(
			message_text = "No features selected (or only intercept); all treatment effects estimated to be 0.",
			verbose = verbose,
			G = G,
			c_names = c_names,
			q = q,
			gls = gls,
			beta_hat = rep(0, p),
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
			theta_hat = theta_hat,
			include_theta = TRUE,
			cv_seed_used = cv_seed_used
		))
	}

	theta_hat_slopes <- theta_hat[2:(p + 1)]
	unshrink <- .ridge_unshrink_factor(add_ridge, lambda_ridge, N, T)
	if (unshrink != 1) {
		theta_hat[1L] <- theta_hat[1L] -
			(unshrink - 1) * sum(scale_center * theta_hat_slopes)
		theta_hat_slopes <- theta_hat_slopes * unshrink
		theta_hat[2:(p + 1)] <- theta_hat_slopes
	}
	sel_feat_inds <- which(theta_hat_slopes != 0)
	sel_treat_inds <- sel_feat_inds[sel_feat_inds %in% treat_inds]

	stopifnot(length(sel_treat_inds) == length(unique(sel_treat_inds)))
	stopifnot(length(sel_treat_inds) <= length(sel_feat_inds))
	stopifnot(length(sel_treat_inds) <= length(treat_inds))
	stopifnot(is.integer(sel_treat_inds) | is.numeric(sel_treat_inds))

	# Indices (1..num_treats) of non-zero transformed treatment coefficients.
	theta_hat_treat_block_transformed = theta_hat_slopes[treat_inds]
	sel_treat_inds_shifted <- which(theta_hat_treat_block_transformed != 0)

	stopifnot(all(sel_treat_inds_shifted >= 1))
	stopifnot(all(sel_treat_inds_shifted <= num_treats))

	if (length(sel_treat_inds_shifted) == 0) {
		# Untransform back to beta basis at the caller (`.build_selected_out_result()`
		# is parameterization-agnostic).
		beta_hat_early_exit <- untransformCoefImproved(
			beta_hat_mod = theta_hat_slopes,
			first_inds = first_inds,
			T = T,
			G = G,
			p = p,
			d = d,
			num_treats = num_treats,
			fusion_structure = fusion_structure,
			d_inv_treat = d_inv_treat
		)

		return(.build_selected_out_result(
			message_text = "No treatment features selected; all treatment effects estimated to be 0.",
			verbose = verbose,
			G = G,
			c_names = c_names,
			q = q,
			gls = gls,
			beta_hat = beta_hat_early_exit,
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
			theta_hat = theta_hat,
			include_theta = TRUE,
			cv_seed_used = cv_seed_used
		))
	}

	beta_hat <- untransformCoefImproved(
		beta_hat_mod = theta_hat_slopes,
		first_inds = first_inds,
		T = T,
		G = G,
		p = p,
		d = d,
		num_treats = num_treats,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat
	)

	tes <- beta_hat[treat_inds]

	stopifnot(length(tes) == num_treats)
	stopifnot(all(theta_hat_slopes[treat_inds][sel_treat_inds_shifted] != 0))
	stopifnot(all(
		theta_hat_slopes[treat_inds][setdiff(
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
		X_ints = X_ints,
		beta_hat = beta_hat,
		treat_int_inds = treat_int_inds,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		G = G,
		N = N,
		T = T,
		fused = TRUE,
		# `gls = FALSE` skips variance estimation, so oracle SEs cannot run
		# (`debiasedATT()`'s cluster-robust sandwich needs none).
		calc_ses = (q < 1) && gls,
		include_selected = TRUE,
		alpha = alpha,
		se_type = se_type,
		y_final = y_final,
		fusion_structure = fusion_structure,
		d_inv_treat = d_inv_treat
	)

	cohort_te_df <- res$cohort_te_df
	cohort_tes <- res$cohort_tes
	cohort_te_ses <- res$cohort_te_ses
	psi_mat <- res$psi_mat
	gram_inv <- res$gram_inv
	d_inv_treat_sel <- res$d_inv_treat_sel
	calc_ses <- res$calc_ses
	sandwich_full <- res$sandwich_full
	treat_block_mask <- res$treat_block_mask
	mean_if <- res$mean_if

	rm(res)

	if (calc_ses) {
		stopifnot(nrow(d_inv_treat_sel) == num_treats)
		stopifnot(ncol(d_inv_treat_sel) == length(sel_treat_inds_shifted))
	}

	theta_hat_treat_sel_for_att <- theta_hat_slopes[sel_treat_inds]

	att_pair <- .compute_att_pair(
		te_fn_name = "getTeResults2",
		base_args = list(
			sig_eps_sq = sig_eps_sq,
			N = N,
			T = T,
			G = G,
			num_treats = num_treats,
			cohort_tes = cohort_tes,
			psi_mat = psi_mat,
			gram_inv = gram_inv,
			sel_treat_inds_shifted = sel_treat_inds_shifted,
			d_inv_treat_sel = d_inv_treat_sel,
			first_inds = first_inds,
			theta_hat_treat_sel = theta_hat_treat_sel_for_att,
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
		indep_count_data_available = indep_count_data_available,
		assert_att_se = (q < 1) & calc_ses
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
		theta_hat = theta_hat,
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
		# Seed passed to set.seed() before CV fold draw (NA_integer_ under BIC).
		cv_seed_used = cv_seed_used
	))
}
