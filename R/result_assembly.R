# Early-exit result assembly for the FETWFE / BETWFE fitting cores.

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
	ret_se <- if (ses_valid) 0 else NA

	# Double se / ci_low / ci_high, as in getCohortATTsFinal().
	catt_df_to_ret <- data.frame(
		cohort = c_names,
		estimate = rep(0, G),
		se = rep(as.numeric(ret_se), G),
		ci_low = rep(as.numeric(ret_se), G),
		ci_high = rep(as.numeric(ret_se), G),
		p_value = rep(NA_real_, G),
		selected = rep(FALSE, G),
		stringsAsFactors = FALSE
	)
	# Attach `catt_df` S3 class so [[ / $ / [ accessors fire R/catt_df_class.R's
	# migration error on old Title-Case column names.
	class(catt_df_to_ret) <- c("catt_df", "data.frame")

	# `keep` encodes the contractual field ordering (`theta_hat` slots between
	# `catt_df` and `beta_hat` for FETWFE and is omitted for BETWFE).
	ret_var <- if (ses_valid) 0 else NA

	out <- list(
		in_sample_att_hat = 0,
		in_sample_att_se = ret_se,
		in_sample_att_se_no_prob = ret_se,
		in_sample_att_var_1 = ret_var,
		in_sample_att_var_2 = ret_var,
		indep_att_hat = 0,
		indep_att_se = ret_se,
		indep_att_var_1 = ret_var,
		indep_att_var_2 = ret_var,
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
		"indep_att_hat",
		"indep_att_se",
		"indep_att_var_1",
		"indep_att_var_2",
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
