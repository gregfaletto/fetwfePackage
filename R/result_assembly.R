# Result assembly for the FETWFE, BETWFE, ETWFE, and TWFE-with-covariates estimators.

#' @title Build the "no features selected" early-exit return list shared by
#'   `fetwfe_core()` and `betwfe_core()`
#'
#' @description
#' Builds the all-zero CATT/ATT early-exit return list for the intercept-only
#' and no-treatment-selected branches of `fetwfe_core()` and `betwfe_core()`.
#' Callers compute final `beta_hat` (including `add_ridge` scaling and, for
#' FETWFE, `untransformCoefImproved()`) and pass it in; this helper enforces
#' the contractual field ordering.
#'
#' @param message_text Character scalar emitted via `message()` when `verbose`.
#' @param verbose Logical; emit `message_text`.
#' @param G,N,T,d,p Integers; panel and design dimensions.
#' @param c_names Character vector (length `G`) of cohort labels.
#' @param q Numeric; bridge exponent. Combined with `gls` into
#'   `ses_valid <- (q < 1) && gls`.
#' @param gls Logical (default `TRUE` so BETWFE callers keep `q < 1`); `FALSE`
#'   reports `calc_ses = FALSE` and `NA` SEs.
#' @param beta_hat Numeric vector (length `p`); caller-computed final slopes.
#' @param treat_inds,treat_int_inds Integer vectors of treatment column indices.
#' @param cohort_probs,indep_cohort_probs Conditional cohort probabilities from
#'   `prep_for_etwfe_regression()`.
#' @param cohort_probs_overall,indep_cohort_probs_overall Unconditional cohort
#'   probabilities.
#' @param sig_eps_sq,sig_eps_c_sq Numeric variance components.
#' @param lambda.max,lambda.min,lambda_star Numeric bridge penalty endpoints and
#'   selected lambda.
#' @param lambda.max_model_size,lambda.min_model_size,lambda_star_model_size
#'   Integer model sizes.
#' @param X_ints,y,X_final,y_final Original and processed design/response.
#' @param theta_hat Optional numeric vector (length `p + 1`, with intercept) for
#'   FETWFE; default `NULL`.
#' @param include_theta Logical; if `TRUE`, inserts `theta_hat` between
#'   `catt_df` and `beta_hat` (FETWFE field order). Default `FALSE`.
#' @param cv_seed_used Integer seed used for CV, or `NA_integer_`.
#'
#' @return Early-exit result list (omitting `theta_hat` for BETWFE, including
#'   it for FETWFE). Field `names()` ordering is load-bearing for
#'   `tests/testthat/_snaps/print-method-snapshot.md` and the constructors in
#'   `R/class_helpers.R`.
#'
#' @keywords internal
#' @noRd
.build_selected_out_result <- function(
	message_text,
	verbose,
	G,
	c_names,
	q,
	gls = TRUE,
	beta_hat,
	treat_inds,
	treat_int_inds,
	cohort_probs,
	indep_cohort_probs,
	cohort_probs_overall,
	indep_cohort_probs_overall,
	sig_eps_sq,
	sig_eps_c_sq,
	lambda.max,
	lambda.max_model_size,
	lambda.min,
	lambda.min_model_size,
	lambda_star,
	lambda_star_model_size,
	X_ints,
	y,
	X_final,
	y_final,
	N,
	T,
	d,
	p,
	theta_hat = NULL,
	include_theta = FALSE,
	cv_seed_used = NA_integer_
) {
	if (verbose) {
		message(message_text)
	}

	# Same condition as the normal path (`calc_ses = (q < 1) && gls`): a
	# `gls = FALSE` fit has no oracle SE, so its degenerate SE is NA -- and
	# `calc_ses`, `ret_se`, and `ret_var` must agree or the C1 SE-consistency
	# validator trips at fit construction.
	ses_valid <- (q < 1) && gls
	ret_se <- if (ses_valid) 0 else NA_real_

	# Double se / ci_low / ci_high, as in getCohortATTsFinal().
	catt_df_to_ret <- data.frame(
		cohort = c_names,
		estimate = rep(0, G),
		se = rep(ret_se, G),
		ci_low = rep(ret_se, G),
		ci_high = rep(ret_se, G),
		p_value = rep(NA_real_, G),
		selected = rep(FALSE, G),
		stringsAsFactors = FALSE
	)
	# Attach `catt_df` S3 class so [[ / $ / [ accessors fire R/catt_df_class.R's
	# migration error on old Title-Case column names.
	class(catt_df_to_ret) <- c("catt_df", "data.frame")

	# `keep` encodes the contractual field ordering (`theta_hat` slots between
	# `catt_df` and `beta_hat` for FETWFE and is omitted for BETWFE).
	ret_var <- if (ses_valid) 0 else NA_real_

	out <- list(
		in_sample_att_hat = 0,
		in_sample_att_se = ret_se,
		in_sample_att_se_no_prob = ret_se,
		in_sample_att_var_1 = ret_var,
		in_sample_att_var_2 = ret_var,
		in_sample_att_var_3 = ret_var,
		indep_att_hat = 0,
		indep_att_se = ret_se,
		indep_att_var_1 = ret_var,
		indep_att_var_2 = ret_var,
		indep_att_var_3 = ret_var,
		catt_hats = setNames(rep(0, G), c_names),
		catt_ses = setNames(rep(ret_se, G), c_names),
		catt_df = catt_df_to_ret,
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
		calc_ses = ses_valid,
		cv_seed_used = cv_seed_used
	)

	keep <- c(
		"in_sample_att_hat",
		"in_sample_att_se",
		"in_sample_att_se_no_prob",
		"in_sample_att_var_1",
		"in_sample_att_var_2",
		"in_sample_att_var_3",
		"indep_att_hat",
		"indep_att_se",
		"indep_att_var_1",
		"indep_att_var_2",
		"indep_att_var_3",
		"catt_hats",
		"catt_ses",
		"catt_df",
		if (include_theta) "theta_hat",
		"beta_hat",
		"treat_inds",
		"treat_int_inds",
		"cohort_probs",
		"indep_cohort_probs",
		"cohort_probs_overall",
		"indep_cohort_probs_overall",
		"sig_eps_sq",
		"sig_eps_c_sq",
		"lambda.max",
		"lambda.max_model_size",
		"lambda.min",
		"lambda.min_model_size",
		"lambda_star",
		"lambda_star_model_size",
		"X_ints",
		"y",
		"X_final",
		"y_final",
		"N",
		"T",
		"G",
		"d",
		"p",
		"calc_ses",
		"cv_seed_used"
	)
	out[keep]
}

#' Select `indep_*` vs `in_sample_*` ATT/SE/cohort-probability outputs from a
#' `*_core()` result (`q` distinguishes bridge vs OLS SE non-NA guards).
#' @keywords internal
#' @noRd
.select_att_branch <- function(
	res,
	indep_count_data_available,
	q = NA
) {
	uses_bridge <- !is.na(q)

	if (indep_count_data_available) {
		stopifnot(!is.na(res$indep_att_hat))

		if (uses_bridge) {
			if (q < 1 && res$calc_ses) {
				stopifnot(!is.na(res$indep_att_se))
			}
		} else {
			if (res$calc_ses) {
				stopifnot(!is.na(res$indep_att_se))
			}
		}

		stopifnot(all(!is.na(res$indep_cohort_probs)))
		att_hat <- res$indep_att_hat
		att_se <- res$indep_att_se
		att_var_1 <- res$indep_att_var_1
		att_var_2 <- res$indep_att_var_2
		att_var_3 <- res$indep_att_var_3
		cohort_probs <- res$indep_cohort_probs
		cohort_probs_overall <- res$indep_cohort_probs_overall
		# Preserve cohort-year labels on unnamed indep vectors (.fit_cohort_labels()).
		names(cohort_probs) <- names(res$cohort_probs)
		names(cohort_probs_overall) <- names(res$cohort_probs_overall)
	} else {
		if (uses_bridge) {
			stopifnot(!is.na(res$in_sample_att_hat))

			if (q < 1 && res$calc_ses) {
				stopifnot(!is.na(res$in_sample_att_se))
			}
		}

		att_hat <- res$in_sample_att_hat
		att_se <- res$in_sample_att_se
		att_var_1 <- res$in_sample_att_var_1
		att_var_2 <- res$in_sample_att_var_2
		att_var_3 <- res$in_sample_att_var_3
		cohort_probs <- res$cohort_probs
		cohort_probs_overall <- res$cohort_probs_overall
	}

	list(
		att_hat = att_hat,
		att_se = att_se,
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		att_var_3 = att_var_3,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall
	)
}

#' Map finite-sample variance pieces (`att_var_1`, `att_var_2`, `att_var_3`) to
#' paper-notation slots (`V_1 = N * att_var_1`, `V_2 = N * att_var_2`,
#' `V_3 = N * att_var_3` (Eq. `v.mu.est.def`), `tilde_v_N = hat_v_N / T`,
#' giving `att_se = sqrt(tilde_v_N / N)` in Eq. `conf.int.form`'s Wald interval;
#' `tilde_v_N_C` Eq. `v.n.r.t.att.const`, `tilde_v_N_C_pi_hat`
#' Eq. `v.n.r.t.att.rand`, `tilde_v_N_C_pi_hat_cons` Eq. `v.n.r.t.att.rand.cons`,
#' `tilde_v_N_cons` Eq. `var.est.kock.wooldridge.subgauss.cons`). Under
#' `se_type = "cluster"`, `V_1` is the Liang-Zeger cluster-sandwich term.
#' @keywords internal
#' @noRd
.build_variance_components <- function(
	att_var_1,
	att_var_2,
	att_var_3,
	N,
	T,
	se_type,
	indep_counts_used
) {
	if (is.na(att_var_1) || is.na(att_var_2) || is.na(att_var_3)) {
		return(list(
			att_var_1 = NA_real_,
			att_var_2 = NA_real_,
			att_var_3 = NA_real_,
			V_1 = NA_real_,
			V_2 = NA_real_,
			V_3 = NA_real_,
			tilde_v_N = NA_real_,
			hat_v_N = NA_real_,
			tilde_v_N_C = NA_real_,
			tilde_v_N_C_pi_hat = NA_real_,
			tilde_v_N_C_pi_hat_cons = NA_real_,
			tilde_v_N_cons = NA_real_,
			se_type = se_type,
			indep_counts_used = indep_counts_used
		))
	}

	# Tight Gaussian (Theorem 6.4(c')) and Cauchy-Schwarz bound (Theorem 6.4(c)).
	att_var_fixed <- att_var_1 + att_var_3
	att_var_tight <- att_var_fixed + att_var_2
	att_var_cons <- att_var_fixed +
		att_var_2 +
		2 * sqrt(att_var_fixed * att_var_2)

	att_var_headline <- .combine_att_variance(
		att_var_fixed,
		att_var_2,
		indep_counts_used,
		se_type
	)

	V_1 <- N * att_var_1
	V_2 <- N * att_var_2
	V_3 <- N * att_var_3
	tilde_v_N <- N * att_var_headline
	hat_v_N <- T * tilde_v_N

	list(
		att_var_1 = att_var_1,
		att_var_2 = att_var_2,
		att_var_3 = att_var_3,
		V_1 = V_1,
		V_2 = V_2,
		V_3 = V_3,
		tilde_v_N = tilde_v_N,
		hat_v_N = hat_v_N,
		tilde_v_N_C = N * att_var_fixed,
		tilde_v_N_C_pi_hat = N * att_var_tight,
		tilde_v_N_C_pi_hat_cons = N * att_var_cons,
		tilde_v_N_cons = N * att_var_cons,
		se_type = se_type,
		indep_counts_used = indep_counts_used
	)
}

#' Check that every cohort has at least `d + 1` units for `etwfe()` (warns when
#' `add_ridge = TRUE`, stops otherwise); skipped by `twfeCovs()`.
#' @keywords internal
#' @noRd
.check_cohort_rank_for_ols <- function(in_sample_counts, G, d, add_ridge) {
	warning_flag <- FALSE
	for (g in 1:(G + 1)) {
		if (in_sample_counts[g] < d + 1) {
			if (add_ridge) {
				warning_flag <- TRUE
			} else {
				stop(
					"At least one cohort contains fewer than d + 1 units. The design matrix is rank-deficient. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE."
				)
			}
		}
	}
	if (warning_flag) {
		warning(
			"At least one cohort contains fewer than d + 1 units. The design matrix is rank-deficient. Calculating standard errors will not be possible, and estimating treatment effects is only possible using add_ridge = TRUE."
		)
	}
	invisible(NULL)
}

#' Shared post-prep assembly for `etwfe()` and `twfeCovs()` (prep and
#' arg-normalization stay in each entry point). `field_order` preserves each
#' estimator's historical top-level field order for `identical()` consumers.
#' @keywords internal
#' @noRd
.assemble_ols_estimator <- function(
	prep,
	core_fn,
	validator_fn,
	class_name,
	field_order,
	indep_counts,
	sig_eps_sq,
	sig_eps_c_sq,
	verbose,
	alpha,
	add_ridge,
	se_type,
	ci_type,
	response,
	time_var,
	unit_var,
	treatment,
	covs_orig
) {
	# d + 1 units/cohort is required only by etwfe()'s full interaction design;
	# twfeCovs() fits the collapsed design, where singular designs are caught
	# downstream by getGramInv() (calc_ses = FALSE) and the OLS core's NA check.
	if (!identical(class_name, "twfeCovs")) {
		.check_cohort_rank_for_ols(
			in_sample_counts = prep$in_sample_counts,
			G = prep$G,
			d = prep$d,
			add_ridge = add_ridge
		)
	}

	res <- core_fn(
		X_ints = prep$X_ints,
		y = prep$y,
		in_sample_counts = prep$in_sample_counts,
		N = prep$N,
		T = prep$T,
		d = prep$d,
		p = prep$p,
		num_treats = prep$num_treats,
		first_inds = prep$first_inds,
		indep_counts = indep_counts,
		sig_eps_sq = sig_eps_sq,
		sig_eps_c_sq = sig_eps_c_sq,
		verbose = verbose,
		alpha = alpha,
		add_ridge = add_ridge,
		se_type = se_type
	)

	att_branch <- .select_att_branch(
		res,
		indep_count_data_available = prep$indep_count_data_available
	)
	att_hat <- att_branch$att_hat
	att_se <- att_branch$att_se
	cohort_probs <- att_branch$cohort_probs
	cohort_probs_overall <- att_branch$cohort_probs_overall

	att_p_value <- .compute_p_values(att_hat, att_se)

	variance_components <- .build_variance_components(
		att_var_1 = att_branch$att_var_1,
		att_var_2 = att_branch$att_var_2,
		att_var_3 = att_branch$att_var_3,
		N = res$N,
		T = res$T,
		se_type = se_type,
		indep_counts_used = prep$indep_count_data_available
	)

	out <- list(
		att_hat = att_hat,
		att_se = att_se,
		att_p_value = att_p_value,
		catt_hats = res$catt_hats,
		catt_ses = res$catt_ses,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		catt_df = res$catt_df,
		beta_hat = res$beta_hat,
		treat_inds = res$treat_inds,
		treat_int_inds = res$treat_int_inds,
		sig_eps_sq = res$sig_eps_sq,
		sig_eps_c_sq = res$sig_eps_c_sq,
		X_ints = res$X_ints,
		y = res$y,
		X_final = res$X_final,
		y_final = res$y_final,
		N = res$N,
		T = res$T,
		G = res$G,
		R = res$G,
		d = res$d,
		p = res$p,
		alpha = alpha,
		calc_ses = res$calc_ses,
		se_type = se_type,
		indep_counts_used = prep$indep_count_data_available,
		y_mean = prep$y_mean,
		response_col_name = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs_orig,
		ci_type = ci_type,
		# FALSE until .finalize_ci_type() applies a band (stays FALSE if pointwise).
		catt_band_applied = FALSE
	)

	# Preserve twfeCovs's historical field order (`alpha` after `se_type`).
	if (field_order == "twfeCovs") {
		ord <- names(out)
		ord <- ord[ord != "alpha"]
		ord <- append(ord, "alpha", after = match("se_type", ord))
		out <- out[ord]
	}

	out$internal <- list(
		X_ints = res$X_ints,
		y = res$y,
		X_final = res$X_final,
		y_final = res$y_final,
		calc_ses = res$calc_ses,
		variance_components = variance_components,
		first_year = prep$first_year
	)

	validator_fn(out)
	class(out) <- class_name
	# Runs after classing; no-op unless ci_type == "simultaneous".
	out <- .finalize_ci_type(out, alpha = alpha)
	out
}

#' Shared final-object assembler for `betwfe()` and `fetwfe()` (sibling of
#' `.assemble_ols_estimator()`). `is_fetwfe` controls the only structural
#' differences: top-level `fusion_structure`/`fusion_matrix` vs `betwfe`'s
#' top-level design/response copies, `alpha`/`calc_ses` ordering, and
#' `theta_hat`/`d_inv_treat` in `$internal`.
#' @keywords internal
#' @noRd
.assemble_bridge_estimator <- function(
	res,
	q,
	indep_count_data_available,
	lambda_selection,
	cv_folds,
	alpha,
	se_type,
	ci_type,
	y_mean,
	response,
	time_var,
	unit_var,
	treatment,
	covs_orig,
	first_year,
	is_fetwfe,
	fusion_structure = NULL,
	fusion_matrix = NULL,
	d_inv_treat = NULL
) {
	att_branch <- .select_att_branch(
		res,
		indep_count_data_available = indep_count_data_available,
		q = q
	)
	att_hat <- att_branch$att_hat
	att_se <- att_branch$att_se
	cohort_probs <- att_branch$cohort_probs
	cohort_probs_overall <- att_branch$cohort_probs_overall

	att_p_value <- .compute_p_values(att_hat, att_se)
	att_selected <- att_hat != 0

	variance_components <- .build_variance_components(
		att_var_1 = att_branch$att_var_1,
		att_var_2 = att_branch$att_var_2,
		att_var_3 = att_branch$att_var_3,
		N = res$N,
		T = res$T,
		se_type = se_type,
		indep_counts_used = indep_count_data_available
	)

	head <- list(
		att_hat = att_hat,
		att_se = att_se,
		att_p_value = att_p_value,
		att_selected = att_selected,
		catt_hats = res$catt_hats,
		catt_ses = res$catt_ses,
		cohort_probs = cohort_probs,
		cohort_probs_overall = cohort_probs_overall,
		catt_df = res$catt_df,
		beta_hat = res$beta_hat,
		treat_inds = res$treat_inds,
		treat_int_inds = res$treat_int_inds,
		sig_eps_sq = res$sig_eps_sq,
		sig_eps_c_sq = res$sig_eps_c_sq,
		lambda.max = res$lambda.max,
		lambda.max_model_size = res$lambda.max_model_size,
		lambda.min = res$lambda.min,
		lambda.min_model_size = res$lambda.min_model_size,
		lambda_star = res$lambda_star,
		lambda_star_model_size = res$lambda_star_model_size,
		lambda_selection = lambda_selection,
		cv_folds = if (lambda_selection == "cv") {
			as.integer(cv_folds)
		} else {
			NA_integer_
		},
		cv_seed = res$cv_seed_used
	)

	# Keep fusion_matrix inside list() so its slot name survives when NULL
	# (post-hoc `out$x <- NULL` drops the name).
	block_a <- if (is_fetwfe) {
		list(fusion_structure = fusion_structure, fusion_matrix = fusion_matrix)
	} else {
		list(
			X_ints = res$X_ints,
			y = res$y,
			X_final = res$X_final,
			y_final = res$y_final
		)
	}

	dims <- list(
		N = res$N,
		T = res$T,
		G = res$G,
		R = res$G,
		d = res$d,
		p = res$p
	)

	# Preserve historical alpha/calc_ses order (pinned by
	# test-bridge-out-list-field-order-343.R).
	block_b <- if (is_fetwfe) {
		list(alpha = alpha, calc_ses = res$calc_ses)
	} else {
		list(calc_ses = res$calc_ses, alpha = alpha)
	}

	tail <- list(
		se_type = se_type,
		indep_counts_used = indep_count_data_available,
		y_mean = y_mean,
		response_col_name = response,
		time_var = time_var,
		unit_var = unit_var,
		treatment = treatment,
		covs = covs_orig,
		ci_type = ci_type,
		# FALSE until .finalize_ci_type() applies a band (stays FALSE if pointwise).
		catt_band_applied = FALSE
	)

	out <- c(head, block_a, dims, block_b, tail)

	# Keep d_inv_treat inside list() so its slot name survives when NULL.
	out$internal <- c(
		list(
			X_ints = res$X_ints,
			y = res$y,
			X_final = res$X_final,
			y_final = res$y_final
		),
		if (is_fetwfe) list(theta_hat = res$theta_hat) else list(),
		list(
			calc_ses = res$calc_ses,
			variance_components = variance_components,
			first_year = first_year
		),
		if (is_fetwfe) list(d_inv_treat = d_inv_treat) else list()
	)

	# .finalize_ci_type() needs class set; no-op unless ci_type == "simultaneous".
	if (is_fetwfe) {
		.validate_fetwfe(out)
		class(out) <- "fetwfe"
	} else {
		.validate_betwfe(out)
		class(out) <- "betwfe"
	}
	out <- .finalize_ci_type(out, alpha = alpha)
	out
}
