# Unit tests for `.compute_att_pair()` (R/variance_machinery.R): field mapping,
# `assert_att_se` guard, and `indep_precheck` ordering. First argument is
# `te_fn_name` (a character scalar resolved in the package namespace).

# Identity `psi_mat` and `gram_inv` make `att_var_1` hand-derivable (1/300).
.cap429_base_args <- list(
	sig_eps_sq = 1,
	N = 50L,
	T = 3L,
	G = 2L,
	num_treats = 2L,
	cohort_tes = c(1, 2),
	psi_mat = matrix(c(1, 0, 0, 1), nrow = 2L, ncol = 2L),
	gram_inv = diag(2),
	tes = c(0.5, 1.5),
	calc_ses = TRUE
)

.cap429_in_sample_probs <- list(
	cohort_probs = c(0.5, 0.5),
	cohort_probs_overall = c(0.2, 0.2)
)

test_that(".compute_att_pair() maps the in-sample fields correctly (#429 item 5)", {
	out <- fetwfe:::.compute_att_pair(
		"getTeResultsOLS",
		.cap429_base_args,
		.cap429_in_sample_probs,
		list(),
		FALSE
	)

	expect_identical(
		names(out),
		c(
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
			"indep_att_var_3"
		)
	)

	expect_identical(
		out$in_sample_att_se_no_prob,
		sqrt(out$in_sample_att_var_1)
	)

	# No covariate interactions in these arguments.
	expect_identical(out$in_sample_att_var_3, 0)

	# Non-vacuity: the two SEs coincide when att_var_2 == 0.
	expect_true(out$in_sample_att_var_2 > 0)
	expect_false(isTRUE(all.equal(
		out$in_sample_att_se,
		out$in_sample_att_se_no_prob
	)))

	# Hand-derived: sig_eps_sq * sum(cohort_probs^2) / (N * T) = 1 * 0.5 / 150.
	# Use expect_equal() (not expect_identical()) across BLAS implementations.
	# Identity psi_mat/gram_inv pins scaling here, not the quadratic form.
	expect_equal(out$in_sample_att_var_1, 1 / 300)

	expect_true(is.na(out$indep_att_hat))
	expect_true(is.na(out$indep_att_se))
	expect_true(is.na(out$indep_att_var_1))
	expect_true(is.na(out$indep_att_var_2))
	expect_true(is.na(out$indep_att_var_3))
})

test_that(".compute_att_pair()'s assert_att_se guard fires on an NA SE (#429 item 5)", {
	no_se_args <- .cap429_base_args
	no_se_args$calc_ses <- FALSE

	# Anchor on the field name rather than base R's stopifnot() deparse format.
	expect_error(
		fetwfe:::.compute_att_pair(
			"getTeResultsOLS",
			no_se_args,
			.cap429_in_sample_probs,
			list(),
			FALSE,
			assert_att_se = TRUE
		),
		"in_sample_att_se",
		fixed = TRUE
	)

	out <- fetwfe:::.compute_att_pair(
		"getTeResultsOLS",
		no_se_args,
		.cap429_in_sample_probs,
		list(),
		FALSE,
		assert_att_se = FALSE
	)
	expect_true(is.na(out$in_sample_att_se))
})

test_that(".compute_att_pair() runs indep_precheck once, before the independent call (#429 item 5)", {
	indep_probs_args <- list(
		cohort_probs = c(0.4, 0.6),
		cohort_probs_overall = c(0.2, 0.2)
	)

	n_calls <- 0L
	out <- fetwfe:::.compute_att_pair(
		"getTeResultsOLS",
		.cap429_base_args,
		.cap429_in_sample_probs,
		indep_probs_args,
		TRUE,
		indep_precheck = function() n_calls <<- n_calls + 1L
	)
	expect_identical(n_calls, 1L)
	expect_true(is.finite(out$indep_att_hat))
	expect_equal(out$indep_att_hat, 1.6)
	expect_equal(out$in_sample_att_hat, 1.5)

	n_calls_off <- 0L
	out_off <- fetwfe:::.compute_att_pair(
		"getTeResultsOLS",
		.cap429_base_args,
		.cap429_in_sample_probs,
		indep_probs_args,
		FALSE,
		indep_precheck = function() n_calls_off <<- n_calls_off + 1L
	)
	expect_identical(n_calls_off, 0L)
	expect_true(is.na(out_off$indep_att_hat))
	expect_true(is.na(out_off$indep_att_se))
	expect_true(is.na(out_off$indep_att_var_1))
	expect_true(is.na(out_off$indep_att_var_2))

	# Poison with a length mismatch (NA in cohort_probs does not error in
	# getTeResultsOLS()).
	poisoned <- list(
		cohort_probs = c(0.3, 0.3, 0.4),
		cohort_probs_overall = c(0.2, 0.2)
	)

	# Without precheck, the independent call itself errors (don't pin base R's
	# `%*%` message wording). With a stopping precheck below, the precheck error
	# displaces it, proving ordering.
	e_no_pre <- tryCatch(
		fetwfe:::.compute_att_pair(
			"getTeResultsOLS",
			.cap429_base_args,
			.cap429_in_sample_probs,
			poisoned,
			TRUE
		),
		error = function(e) e
	)
	expect_s3_class(e_no_pre, "error")
	expect_false(grepl("PRECHECK", conditionMessage(e_no_pre), fixed = TRUE))

	n_calls_order <- 0L
	expect_error(
		fetwfe:::.compute_att_pair(
			"getTeResultsOLS",
			.cap429_base_args,
			.cap429_in_sample_probs,
			poisoned,
			TRUE,
			indep_precheck = function() {
				n_calls_order <<- n_calls_order + 1L
				stop("PRECHECK-RAN-FIRST")
			}
		),
		"PRECHECK-RAN-FIRST",
		fixed = TRUE
	)
	expect_identical(n_calls_order, 1L)
})
