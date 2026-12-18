# Numeric (not lexicographic) cohort sorting in .truncate_catt() and
# tidy.fetwfe() when cohort labels include >= 10.

# Mixed 1- and 2-digit labels (2..12) separate numeric from lex sort.
.make_catt_df_11 <- function() {
	out <- data.frame(
		cohort = as.character(2:12),
		estimate = seq(0.01, 0.11, length.out = 11),
		se = rep(0.005, 11),
		ci_low = seq(0.0, 0.10, length.out = 11),
		ci_high = seq(0.02, 0.12, length.out = 11),
		p_value = rep(0.05, 11),
		selected = rep(TRUE, 11),
		stringsAsFactors = FALSE
	)
	class(out) <- c("catt_df", "data.frame")
	out
}

test_that(".truncate_catt sorts cohorts numerically and drops the right cohort on truncation", {
	df <- .make_catt_df_11()

	res <- fetwfe:::.truncate_catt(
		df,
		max_cohorts = 10,
		order_by = "cohort"
	)
	expect_equal(res$cohort, as.character(2:11))
	expect_true(isTRUE(attr(res, "truncated")))
	expect_equal(attr(res, "n_discarded"), 1L)

	expect_false("12" %in% res$cohort)
	expect_true("9" %in% res$cohort)
})

test_that(".truncate_catt full-output sort order is numeric (no truncation)", {
	df <- .make_catt_df_11()
	res <- fetwfe:::.truncate_catt(
		df,
		max_cohorts = 20,
		order_by = "cohort"
	)
	expect_equal(res$cohort, as.character(2:12))
	expect_false(isTRUE(attr(res, "truncated")))
})

test_that("tidy.<class> sorts cohorts numerically when labels include >= 10", {
	skip_if_not_installed("broom")

	# Full validator-compliant mock (tidy.fetwfe() runs .validate_fetwfe()).
	R_test <- 11L
	T_test <- 13L
	d_test <- 2L
	p_test <- 50L
	num_treats <- T_test * R_test - R_test * (R_test + 1L) / 2L # 88
	obj <- list(
		att_hat = 0.05,
		att_se = 0.01,
		att_p_value = 0.001,
		att_selected = TRUE,
		catt_hats = setNames(rep(0.01, R_test), as.character(2:12)),
		catt_ses = setNames(rep(0.005, R_test), as.character(2:12)),
		cohort_probs = rep(1 / (R_test + 5L), R_test), # < 1/(R+1) each so sum < 1
		cohort_probs_overall = rep(1 / (R_test + 5L), R_test),
		catt_df = .make_catt_df_11(),
		beta_hat = rep(0, p_test),
		treat_inds = seq_len(num_treats),
		treat_int_inds = (num_treats + 1L):p_test,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		lambda.max = 1,
		lambda.max_model_size = 1L,
		lambda.min = 0.01,
		lambda.min_model_size = p_test,
		lambda_star = 0.1,
		lambda_star_model_size = 5L,
		lambda_selection = "cv",
		cv_folds = 10L,
		cv_seed = 1300L,
		N = 100L,
		T = T_test,
		G = R_test,
		R = R_test,
		d = d_test,
		p = p_test,
		alpha = 0.05,
		calc_ses = TRUE,
		indep_counts_used = FALSE,
		se_type = "default",
		y_mean = 0,
		response_col_name = "y",
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		ci_type = "pointwise",
		# FALSE skips C10 (simultaneous >= pointwise) on this hand-built catt_df.
		catt_band_applied = FALSE,
		fusion_structure = "cohort",
		# Keep NULL inside list() so the slot name survives for validation.
		fusion_matrix = NULL,
		internal = list(
			X_ints = matrix(0, 100L * T_test, p_test),
			y = rep(0, 100L * T_test),
			X_final = matrix(0, 100L * T_test, p_test),
			y_final = rep(0, 100L * T_test),
			theta_hat = rep(0, p_test + 1L),
			calc_ses = TRUE,
			variance_components = list(
				att_var_1 = NA_real_,
				att_var_2 = NA_real_,
				V_1 = NA_real_,
				V_2 = NA_real_,
				tilde_v_N = NA_real_,
				hat_v_N = NA_real_,
				tilde_v_N_C = NA_real_,
				tilde_v_N_C_pi_hat = NA_real_,
				tilde_v_N_C_pi_hat_cons = NA_real_,
				tilde_v_N_cons = NA_real_,
				se_type = "default",
				indep_counts_used = FALSE
			),
			first_year = 1L,
			d_inv_treat = NULL
		)
	)
	class(obj) <- "fetwfe"

	td <- broom::tidy(obj)
	cohort_rows <- td[td$term != "ATT", ]
	cohort_labels <- sub("^Cohort ", "", cohort_rows$term)

	expect_equal(cohort_labels, as.character(2:12))
	expect_false(identical(cohort_labels, sort(as.character(2:12))))
})
