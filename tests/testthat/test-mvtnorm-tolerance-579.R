# Tests for issue #579: scaled mvtnorm::GenzBretz() integration budgets,
# tightened small-alpha and adaptive adjusted-p tolerances, completion-status
# checks with single retry, classed fetwfe_mvtnorm_tolerance warning, and
# deferral past .fit_band_for_family()'s tryCatch().

.mvtnorm579_cache <- new.env(parent = emptyenv())

make_divorce_fit_579 <- function() {
	if (!exists("divorce_fit", envir = .mvtnorm579_cache, inherits = FALSE)) {
		env <- new.env(parent = emptyenv())
		utils::data("divorce", package = "bacondecomp", envir = env)
		divorce_f <- env$divorce[env$divorce$sex == 2, ]
		fit <- suppressWarnings(fetwfe(
			pdata = divorce_f,
			time_var = "year",
			unit_var = "st",
			treatment = "changed",
			covs = c("murderrate", "lnpersinc", "afdcrolls"),
			response = "suiciderate_elast_jag",
			sig_eps_sq = 0.0344,
			sig_eps_c_sq = 0.1507,
			q = 0.5,
			verbose = FALSE
		))
		assign("divorce_fit", fit, envir = .mvtnorm579_cache)
	}
	get("divorce_fit", envir = .mvtnorm579_cache, inherits = FALSE)
}

make_sim_panel_579 <- function() {
	if (!exists("sim_panel", envir = .mvtnorm579_cache, inherits = FALSE)) {
		coefs <- genCoefs(
			G = 4,
			T = 6,
			d = 2,
			density = 0.5,
			eff_size = 1.5,
			seed = 579L
		)
		sim <- simulateData(
			coefs,
			N = 120,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 579L
		)
		fit <- fetwfeWithSimulatedData(sim)
		assign(
			"sim_panel",
			list(sim = sim, fit = fit),
			envir = .mvtnorm579_cache
		)
	}
	get("sim_panel", envir = .mvtnorm579_cache, inherits = FALSE)
}

# ------------------------------------------------------------------------------
# 1. Direct unit tests for all new internal helpers (#579)
# ------------------------------------------------------------------------------
test_that("mvtnorm budget, tolerance, status, retry, and warning helpers work", {
	# .mvtnorm_maxpts()
	expect_identical(fetwfe:::.mvtnorm_maxpts(2L), 50000L)
	expect_identical(fetwfe:::.mvtnorm_maxpts(26L), 650000L)
	expect_identical(fetwfe:::.mvtnorm_maxpts(80L), 2000000L)
	expect_identical(fetwfe:::.mvtnorm_maxpts(100L), 2000000L)
	expect_identical(fetwfe:::.mvtnorm_maxpts(1e6), 2000000L)

	# .mvtnorm_retry_maxpts()
	expect_identical(fetwfe:::.mvtnorm_retry_maxpts(50000L), 200000L)
	expect_identical(fetwfe:::.mvtnorm_retry_maxpts(650000L), 2000000L)
	expect_identical(fetwfe:::.mvtnorm_retry_maxpts(2000000L), 2000000L)

	# .mvtnorm_crit_abseps()
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.10, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.05, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.01, 5L), 2.5e-4)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.001, 5L), 2.5e-5)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.10, 8L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.05, 8L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.01, 8L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(0.001, 8L), 1e-4)
	expect_equal(fetwfe:::.mvtnorm_crit_abseps(1e-4, 26L), 1e-5)

	# .mvtnorm_pval_abseps()
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(0.2, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(0.001, 5L), 5e-4)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(1e-8, 5L), 1e-4)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(0, 5L), 1e-4)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(NA_real_, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(NaN, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(Inf, 5L), 1e-3)
	expect_equal(fetwfe:::.mvtnorm_pval_abseps(-Inf, 5L), 1e-3)

	# .mvtnorm_pmvnorm_ok() and .mvtnorm_pmvnorm_retryable()
	p_norm <- structure(0.95, error = 1e-4, msg = "Normal Completion")
	p_zero <- structure(0, error = 0, msg = "lower == upper")
	p_uni <- structure(0.95, error = 0, msg = "univariate: using pnorm")
	p_tol <- structure(
		0.95,
		error = 2e-3,
		msg = "Completion with error > abseps"
	)
	p_psd <- structure(
		0,
		error = 1,
		msg = "Covariance matrix not positive semidefinite"
	)
	p_null <- structure(0.95, error = 0)
	p_empty <- structure(0.95, error = 0, msg = character(0))

	expect_true(fetwfe:::.mvtnorm_pmvnorm_ok(p_norm))
	expect_true(fetwfe:::.mvtnorm_pmvnorm_ok(p_zero))
	expect_true(fetwfe:::.mvtnorm_pmvnorm_ok(p_uni))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_ok(p_tol))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_ok(p_psd))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_ok(p_null))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_ok(p_empty))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_ok(NULL))

	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_norm))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_zero))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_uni))
	expect_true(fetwfe:::.mvtnorm_pmvnorm_retryable(p_tol))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_psd))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_null))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(p_empty))
	expect_false(fetwfe:::.mvtnorm_pmvnorm_retryable(NULL))

	# .mvtnorm_qmvnorm_ok()
	expect_true(fetwfe:::.mvtnorm_qmvnorm_ok(
		structure(list(quantile = 2.0), message = "Normal Completion")
	))
	expect_true(fetwfe:::.mvtnorm_qmvnorm_ok(list(quantile = 2.0)))
	expect_false(fetwfe:::.mvtnorm_qmvnorm_ok(
		structure(
			list(quantile = 2.0),
			message = "Maximum number of iterations reached without sufficient accuracy"
		)
	))
	expect_false(fetwfe:::.mvtnorm_qmvnorm_ok(
		structure(list(quantile = 2.0), message = character(0))
	))

	# .mvtnorm_pmvnorm_with_retry(): retry succeeds at 4x maxpts
	rho2 <- matrix(c(1, 0.3, 0.3, 1), 2, 2)
	seen_maxpts <- integer(0)
	res_retry_ok <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_pmvnorm_with_retry(
			lower = c(-2, -2),
			upper = c(2, 2),
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			seen_maxpts <<- c(seen_maxpts, as.integer(algorithm$maxpts))
			if (length(seen_maxpts) == 1L) {
				structure(
					0.9,
					error = 2e-3,
					msg = "Completion with error > abseps"
				)
			} else {
				structure(0.91, error = 5e-4, msg = "Normal Completion")
			}
		},
		.package = "mvtnorm"
	)
	expect_identical(seen_maxpts, c(50000L, 200000L))
	expect_true(res_retry_ok$ok)
	expect_true(res_retry_ok$retried)
	expect_equal(as.numeric(res_retry_ok$prob), 0.91)

	# .mvtnorm_pmvnorm_with_retry(): no redundant retry at cap
	n_cap_calls <- 0L
	res_cap <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_pmvnorm_with_retry(
			lower = c(-2, -2),
			upper = c(2, 2),
			corr = rho2,
			maxpts = 2000000L,
			abseps = 1e-3
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			n_cap_calls <<- n_cap_calls + 1L
			structure(0.9, error = 2e-3, msg = "Completion with error > abseps")
		},
		.package = "mvtnorm"
	)
	expect_identical(n_cap_calls, 1L)
	expect_false(res_cap$ok)
	expect_false(res_cap$retried)

	# .mvtnorm_pmvnorm_with_retry(): no retry on non-retryable status
	n_psd_calls <- 0L
	res_psd <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_pmvnorm_with_retry(
			lower = c(-2, -2),
			upper = c(2, 2),
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			n_psd_calls <<- n_psd_calls + 1L
			structure(
				0,
				error = 1,
				msg = "Covariance matrix not positive semidefinite"
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(n_psd_calls, 1L)
	expect_false(res_psd$ok)
	expect_false(res_psd$retried)
	expect_identical(
		res_psd$msg,
		"Covariance matrix not positive semidefinite"
	)

	# .mvtnorm_qmvnorm_with_retry(): keeps the larger valid quantile on retry
	# (even if a smaller retry passes, without warning when the retry passed),
	# warns when both attempts miss, prefers a normally-completed retry over a
	# larger maxiter try 1, pins dev_tol below alpha = 0.01 for m < 8 and
	# m >= 8, and skips retry when already at the maxpts cap
	q_attempt <- 0L
	res_q_worse <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			q_attempt <<- q_attempt + 1L
			q_ret <- if (q_attempt == 1L) 2.24 else 2.10
			structure(list(quantile = q_ret), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.24) < 1e-8) {
				structure(
					0.947,
					error = 1.5e-3,
					msg = "Completion with error > abseps"
				)
			} else {
				# Smaller passing retry keeps larger try-1 with missed = FALSE
				structure(
					0.9495,
					error = 4e-4,
					msg = "Normal Completion"
				)
			}
		},
		.package = "mvtnorm"
	)
	expect_identical(q_attempt, 2L)
	expect_equal(res_q_worse$crit, 2.24)
	expect_false(res_q_worse$crit_diag$missed)
	expect_true(res_q_worse$crit_diag$retried)
	expect_equal(res_q_worse$crit_diag$dev, 3e-3)
	expect_equal(res_q_worse$crit_diag$dev_tol, 2e-3)

	# When both attempts miss tolerance, larger valid try-1 is kept and missed = TRUE
	q_both_miss <- 0L
	res_q_both_miss <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			q_both_miss <<- q_both_miss + 1L
			q_ret <- if (q_both_miss == 1L) 2.24 else 2.10
			structure(list(quantile = q_ret), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(
				0.947,
				error = 1.5e-3,
				msg = "Completion with error > abseps"
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(q_both_miss, 2L)
	expect_equal(res_q_both_miss$crit, 2.24)
	expect_true(res_q_both_miss$crit_diag$missed)
	expect_true(res_q_both_miss$crit_diag$retried)

	# Normally-completed retry beats a larger try-1 that hit maxiter (pins qmv_ok)
	q_maxiter_vs_ok <- 0L
	res_q_maxiter_vs_ok <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			q_maxiter_vs_ok <<- q_maxiter_vs_ok + 1L
			if (q_maxiter_vs_ok == 1L) {
				structure(
					list(quantile = 2.50),
					message = "Maximum number of iterations reached without sufficient accuracy"
				)
			} else {
				structure(list(quantile = 2.22), message = "Normal Completion")
			}
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(0.9501, error = 4e-4, msg = "Normal Completion")
		},
		.package = "mvtnorm"
	)
	expect_identical(q_maxiter_vs_ok, 2L)
	expect_equal(res_q_maxiter_vs_ok$crit, 2.22)
	expect_false(res_q_maxiter_vs_ok$crit_diag$missed)
	expect_true(res_q_maxiter_vs_ok$crit_diag$retried)

	# Larger retry that passes every check is kept with missed = FALSE
	q_larger_ok <- 0L
	res_q_larger_ok <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			q_larger_ok <<- q_larger_ok + 1L
			q_ret <- if (q_larger_ok == 1L) 2.20 else 2.24
			structure(list(quantile = q_ret), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.20) < 1e-8) {
				structure(
					0.947,
					error = 1.5e-3,
					msg = "Completion with error > abseps"
				)
			} else {
				structure(0.9502, error = 4e-4, msg = "Normal Completion")
			}
		},
		.package = "mvtnorm"
	)
	expect_identical(q_larger_ok, 2L)
	expect_equal(res_q_larger_ok$crit, 2.24)
	expect_false(res_q_larger_ok$crit_diag$missed)
	expect_true(res_q_larger_ok$crit_diag$retried)

	# Pin dev_tol = 2 * alpha / 10 below alpha = 0.01 (m < 8 and m >= 8)
	n_q_small_a <- 0L
	res_q_small_a <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.001,
			corr = rho2,
			maxpts = 50000L,
			abseps = 2.5e-5
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			n_q_small_a <<- n_q_small_a + 1L
			structure(list(quantile = 3.50), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(0.9987, error = 1e-5, msg = "Normal Completion")
		},
		.package = "mvtnorm"
	)
	expect_identical(n_q_small_a, 2L)
	expect_true(res_q_small_a$crit_diag$missed)
	expect_true(res_q_small_a$crit_diag$retried)
	expect_equal(res_q_small_a$crit_diag$dev, 3e-4)
	expect_equal(res_q_small_a$crit_diag$dev_tol, 2e-4)

	rho8 <- matrix(0.3, 8, 8)
	diag(rho8) <- 1
	res_q_small_a8 <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.001,
			corr = rho8,
			maxpts = 200000L,
			abseps = 1e-4
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			structure(list(quantile = 3.80), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(0.9987, error = 1e-5, msg = "Normal Completion")
		},
		.package = "mvtnorm"
	)
	expect_true(res_q_small_a8$crit_diag$missed)
	expect_equal(res_q_small_a8$crit_diag$dev_tol, 2e-4)

	n_q_cap <- 0L
	res_q_cap <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 2000000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			n_q_cap <<- n_q_cap + 1L
			structure(list(quantile = 2.24), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(
				0.945,
				error = 1.5e-3,
				msg = "Completion with error > abseps"
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(n_q_cap, 1L)
	expect_true(res_q_cap$crit_diag$missed)
	expect_false(res_q_cap$crit_diag$retried)

	# .mvtnorm_qmvnorm_with_retry(): Normal Completion post-check with dev > dev_tol
	# still triggers retry and reports missed = TRUE (guards dev_ok directly)
	n_q_devonly <- 0L
	res_q_devonly <- testthat::with_mocked_bindings(
		fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = 0.05,
			corr = rho2,
			maxpts = 50000L,
			abseps = 1e-3
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			n_q_devonly <<- n_q_devonly + 1L
			q_ret <- if (n_q_devonly == 1L) 2.20 else 2.22
			structure(list(quantile = q_ret), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.20) < 1e-8) {
				structure(0.945, error = 5e-4, msg = "Normal Completion")
			} else {
				structure(0.946, error = 5e-4, msg = "Normal Completion")
			}
		},
		.package = "mvtnorm"
	)
	expect_identical(n_q_devonly, 2L)
	expect_equal(res_q_devonly$crit, 2.22)
	expect_true(res_q_devonly$crit_diag$missed)
	expect_true(res_q_devonly$crit_diag$retried)
	expect_equal(res_q_devonly$crit_diag$dev, 4e-3)
	expect_equal(res_q_devonly$crit_diag$dev_tol, 2e-3)
	ws_devonly <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = res_q_devonly$crit_diag,
			pval_diag = list(n_missed = 0L),
			m = 2L
		),
		warning = function(w) {
			ws_devonly[[length(ws_devonly) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_devonly, 1L)
	expect_true(grepl(
		"after retry for the critical value (tail-probability deviation 4.00e-03 > tolerance 2.00e-03)",
		conditionMessage(ws_devonly[[1]]),
		fixed = TRUE
	))

	# .warn_mvtnorm_tolerance(): no-op when neither missed
	expect_no_warning(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(missed = FALSE),
			pval_diag = list(n_missed = 0L),
			m = 5L
		)
	)

	# .warn_mvtnorm_tolerance(): crit-only tolerance miss (retried)
	ws_crit <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(
				missed = TRUE,
				retried = TRUE,
				dev = NA_real_,
				error = 2.5e-3,
				abseps = 1e-3,
				msg = "Completion with error > abseps"
			),
			pval_diag = list(n_missed = 0L),
			m = 5L
		),
		warning = function(w) {
			ws_crit[[length(ws_crit) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_crit, 1L)
	expect_s3_class(ws_crit[[1]], "fetwfe_mvtnorm_tolerance")
	msg_crit <- conditionMessage(ws_crit[[1]])
	expect_false(grepl("simultaneousCIs(): ", msg_crit, fixed = TRUE))
	expect_true(grepl(
		"Analytic max-T multivariate-normal integration did not meet tolerance after retry for the critical value (estimated error 2.50e-03 > abseps 1.00e-03)",
		msg_crit,
		fixed = TRUE
	))
	expect_true(grepl(
		'simultaneousCIs(..., method = "bootstrap")',
		msg_crit,
		fixed = TRUE
	))

	# .warn_mvtnorm_tolerance(): crit tail-probability deviation without retry
	ws_dev <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(
				missed = TRUE,
				retried = FALSE,
				dev = 2.5e-4,
				error = 8e-5,
				abseps = 1e-4,
				msg = "Normal Completion"
			),
			pval_diag = list(n_missed = 0L),
			m = 80L
		),
		warning = function(w) {
			ws_dev[[length(ws_dev) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_dev, 1L)
	msg_dev <- conditionMessage(ws_dev[[1]])
	expect_true(grepl(
		"did not meet tolerance for the critical value (tail-probability deviation 2.50e-04 > tolerance 1.00e-04)",
		msg_dev,
		fixed = TRUE
	))
	expect_false(grepl("after retry", msg_dev, fixed = TRUE))

	# .warn_mvtnorm_tolerance(): pval-only tolerance miss
	ws_pval <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(missed = FALSE),
			pval_diag = list(
				n_missed = 2L,
				n_tol_missed = 2L,
				max_error = 1.8e-3,
				worst_abseps = 5e-4,
				n_other_missed = 0L,
				other_msg = NA_character_
			),
			m = 5L
		),
		warning = function(w) {
			ws_pval[[length(ws_pval) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_pval, 1L)
	msg_pval <- conditionMessage(ws_pval[[1]])
	expect_false(grepl("the critical value", msg_pval, fixed = TRUE))
	expect_true(grepl(
		"2 of 5 adjusted p-values (estimated error 1.80e-03 > abseps 5.00e-04)",
		msg_pval,
		fixed = TRUE
	))

	# .warn_mvtnorm_tolerance(): both missed
	ws_both <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(
				missed = TRUE,
				error = 2.0e-3,
				abseps = 1e-3,
				msg = "Completion with error > abseps"
			),
			pval_diag = list(
				n_missed = 1L,
				n_tol_missed = 1L,
				max_error = 1.5e-3,
				worst_abseps = 1e-3,
				n_other_missed = 0L,
				other_msg = NA_character_
			),
			m = 5L
		),
		warning = function(w) {
			ws_both[[length(ws_both) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_both, 1L)
	msg_both <- conditionMessage(ws_both[[1]])
	expect_true(grepl("the critical value", msg_both, fixed = TRUE))
	expect_true(grepl("1 of 5 adjusted p-values", msg_both, fixed = TRUE))

	# .warn_mvtnorm_tolerance(): non-tolerance statuses never print error > abseps
	for (status_case in c(
		"Maximum number of iterations reached without sufficient accuracy",
		"non-finite or negative quantile"
	)) {
		ws_st <- list()
		withCallingHandlers(
			fetwfe:::.warn_mvtnorm_tolerance(
				crit_diag = list(
					missed = TRUE,
					error = NA_real_,
					abseps = 1e-3,
					msg = status_case
				),
				pval_diag = list(n_missed = 0L),
				m = 5L
			),
			warning = function(w) {
				ws_st[[length(ws_st) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		)
		expect_length(ws_st, 1L)
		msg_st <- conditionMessage(ws_st[[1]])
		expect_true(grepl(
			sprintf("(status: %s)", status_case),
			msg_st,
			fixed = TRUE
		))
		expect_false(grepl("estimated error", msg_st, fixed = TRUE))
		expect_false(grepl("> abseps", msg_st, fixed = TRUE))
	}

	# .warn_mvtnorm_tolerance(): non-PSD pval failure with finite error = 1
	ws_psd <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(missed = FALSE),
			pval_diag = list(
				n_missed = 3L,
				n_tol_missed = 0L,
				max_error = NA_real_,
				worst_abseps = NA_real_,
				n_other_missed = 3L,
				other_msg = "Covariance matrix not positive semidefinite"
			),
			m = 3L
		),
		warning = function(w) {
			ws_psd[[length(ws_psd) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_psd, 1L)
	msg_psd <- conditionMessage(ws_psd[[1]])
	expect_true(grepl(
		"3 of 3 adjusted p-values (status: Covariance matrix not positive semidefinite)",
		msg_psd,
		fixed = TRUE
	))
	expect_false(grepl("estimated error", msg_psd, fixed = TRUE))
	expect_false(grepl("> abseps", msg_psd, fixed = TRUE))

	# .warn_mvtnorm_tolerance(): mixed tolerance + non-PSD pval failure
	ws_mix <- list()
	withCallingHandlers(
		fetwfe:::.warn_mvtnorm_tolerance(
			crit_diag = list(missed = FALSE),
			pval_diag = list(
				n_missed = 2L,
				n_tol_missed = 1L,
				max_error = 1.6e-3,
				worst_abseps = 1e-3,
				n_other_missed = 1L,
				other_msg = "Covariance matrix not positive semidefinite"
			),
			m = 4L
		),
		warning = function(w) {
			ws_mix[[length(ws_mix) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws_mix, 1L)
	msg_mix <- conditionMessage(ws_mix[[1]])
	expect_true(grepl(
		"2 of 4 adjusted p-values (estimated error 1.60e-03 > abseps 1.00e-03; status: Covariance matrix not positive semidefinite)",
		msg_mix,
		fixed = TRUE
	))

	# .maxt_adjusted_p_nd_core(): return shape on normal, z = 0, tol-miss, non-PSD
	rho3 <- matrix(0.4, 3, 3)
	diag(rho3) <- 1
	est3 <- c(2.0, 0.0, 1.5)
	se3 <- rep(1, 3)
	nondeg3 <- rep(TRUE, 3)

	core_norm <- fetwfe:::.with_preserved_rng(
		1L,
		fetwfe:::.maxt_adjusted_p_nd_core(est3, se3, nondeg3, rho3)
	)
	expect_identical(
		names(core_norm),
		c(
			"adjusted_p_values",
			"n_missed",
			"n_tol_missed",
			"max_error",
			"worst_abseps",
			"n_other_missed",
			"other_msg",
			"any_retried"
		)
	)
	expect_identical(core_norm$n_missed, 0L)
	expect_identical(core_norm$n_tol_missed, 0L)
	expect_identical(core_norm$n_other_missed, 0L)
	expect_false(core_norm$any_retried)
	expect_equal(core_norm$adjusted_p_values[2], 1)

	core_tol <- testthat::with_mocked_bindings(
		fetwfe:::.maxt_adjusted_p_nd_core(
			c(2.0, 1.0, 1.5),
			se3,
			nondeg3,
			rho3
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(
				0.9,
				error = 2.2e-3,
				msg = "Completion with error > abseps"
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(core_tol$n_missed, 3L)
	expect_identical(core_tol$n_tol_missed, 3L)
	expect_identical(core_tol$n_other_missed, 0L)
	expect_true(core_tol$any_retried)
	expect_equal(core_tol$max_error, 2.2e-3)
	expect_true(is.finite(core_tol$worst_abseps))

	core_psd <- testthat::with_mocked_bindings(
		fetwfe:::.maxt_adjusted_p_nd_core(
			c(2.0, 1.0, 1.5),
			se3,
			nondeg3,
			rho3
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(
				0,
				error = 1,
				msg = "Covariance matrix not positive semidefinite"
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(core_psd$n_missed, 3L)
	expect_identical(core_psd$n_tol_missed, 0L)
	expect_identical(core_psd$n_other_missed, 3L)
	expect_false(core_psd$any_retried)
	expect_true(is.na(core_psd$max_error))
	expect_identical(
		core_psd$other_msg,
		"Covariance matrix not positive semidefinite"
	)
})

# ------------------------------------------------------------------------------
# 2. Divorce event_study (m = 26) converges with zero error > abseps completions
# ------------------------------------------------------------------------------
test_that("divorce event_study completes with zero error > abseps (#579)", {
	# Slow real-data divorce mvtnorm integration check (#495).
	skip_on_cran()
	skip_if_not_installed("bacondecomp")
	res <- make_divorce_fit_579()

	real_pmvnorm <- mvtnorm::pmvnorm
	msgs <- character(0)
	sci <- testthat::with_mocked_bindings(
		expect_no_warning(simultaneousCIs(res, family = "event_study")),
		pmvnorm = function(...) {
			out <- real_pmvnorm(...)
			m_msg <- attr(out, "msg")
			msgs <<- c(
				msgs,
				if (is.character(m_msg) && length(m_msg) == 1L) {
					m_msg
				} else {
					NA_character_
				}
			)
			out
		},
		.package = "mvtnorm"
	)
	expect_gte(length(msgs), 26L)
	expect_true(all(msgs %in% c("Normal Completion", "lower == upper")))
	expect_identical(sum(msgs == "Completion with error > abseps"), 0L)
	expect_true(is.finite(sci$critical_value))
})

# ------------------------------------------------------------------------------
# 3. alpha = 0.001 tightens qmvnorm and post-check abseps (large and small m)
# ------------------------------------------------------------------------------
test_that("alpha = 0.001 tightens qmvnorm and post-check abseps (#579)", {
	# High-precision small-alpha mvtnorm integration stress check (#495).
	skip_on_cran()
	# Small-m (m < 8): uses alpha / 40 = 2.5e-5 and 4x maxpts (500000L for m = 5)
	panel <- make_sim_panel_579()
	real_qmvnorm <- mvtnorm::qmvnorm
	real_pmvnorm <- mvtnorm::pmvnorm
	q_abseps_sm <- numeric(0)
	q_maxpts_sm <- integer(0)
	chk_abseps_sm <- numeric(0)
	last_q_sm <- NA_real_
	sci_sm <- testthat::with_mocked_bindings(
		expect_no_warning(
			simultaneousCIs(panel$fit, family = "event_study", alpha = 0.001)
		),
		qmvnorm = function(..., corr, algorithm) {
			q_abseps_sm <<- c(q_abseps_sm, algorithm$abseps)
			q_maxpts_sm <<- c(q_maxpts_sm, as.integer(algorithm$maxpts))
			out <- real_qmvnorm(..., corr = corr, algorithm = algorithm)
			last_q_sm <<- out$quantile
			out
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (is.finite(last_q_sm) && abs(upper[1] - last_q_sm) < 1e-12) {
				chk_abseps_sm <<- c(chk_abseps_sm, algorithm$abseps)
			}
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_gte(length(q_abseps_sm), 1L)
	expect_equal(q_abseps_sm, rep(2.5e-5, length(q_abseps_sm)))
	expect_identical(q_maxpts_sm[1L], 500000L)
	expect_gte(length(chk_abseps_sm), 1L)
	expect_equal(chk_abseps_sm, rep(2.5e-5, length(chk_abseps_sm)))
	expect_true(is.finite(sci_sm$critical_value))

	# Large-m (divorce event_study, m = 26): uses alpha / 10 = 1e-4 for both
	# qmvnorm and post-check pmvnorm
	skip_if_not_installed("bacondecomp")
	res <- make_divorce_fit_579()

	seen_abseps <- numeric(0)
	chk_abseps <- numeric(0)
	last_q <- NA_real_
	sci <- testthat::with_mocked_bindings(
		expect_no_warning(
			simultaneousCIs(res, family = "event_study", alpha = 0.001)
		),
		qmvnorm = function(..., corr, algorithm) {
			seen_abseps <<- c(seen_abseps, algorithm$abseps)
			out <- real_qmvnorm(..., corr = corr, algorithm = algorithm)
			last_q <<- out$quantile
			out
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (is.finite(last_q) && abs(upper[1] - last_q) < 1e-12) {
				chk_abseps <<- c(chk_abseps, algorithm$abseps)
			}
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_gte(length(seen_abseps), 1L)
	expect_equal(seen_abseps, rep(1e-4, length(seen_abseps)))
	expect_gte(length(chk_abseps), 1L)
	expect_equal(chk_abseps, rep(1e-4, length(chk_abseps)))
	expect_true(is.finite(sci$critical_value))
})

# ------------------------------------------------------------------------------
# 4. End-to-end retry, aggregation, invalid-quantile, and direct helper behavior
# ------------------------------------------------------------------------------
test_that("direct .maxt_adjusted_p_nd() and simultaneousCIs() retry and aggregate warnings", {
	# Repeated mvtnorm retry and aggregation stress check (#495).
	skip_on_cran()
	# Signature and direct helper checks
	expect_identical(
		names(formals(fetwfe:::.maxt_adjusted_p_nd)),
		c("estimates", "ses", "nondeg", "rho")
	)

	rho4 <- matrix(0.4, 4, 4)
	diag(rho4) <- 1
	est4 <- c(3.2, 0.0, 1.5, 2.2)
	se4 <- rep(1, 4)
	nondeg4 <- rep(TRUE, 4)
	pw4 <- 2 * stats::pnorm(-abs(est4 / se4))

	# Scaled maxpts, adaptive abseps, and zero retries/warnings on z = 0
	real_pmvnorm <- mvtnorm::pmvnorm
	seen_maxpts <- integer(0)
	seen_abseps <- numeric(0)
	adj_direct <- testthat::with_mocked_bindings(
		expect_no_warning(
			fetwfe:::.with_preserved_rng(
				1L,
				fetwfe:::.maxt_adjusted_p_nd(est4, se4, nondeg4, rho4)
			)
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			seen_maxpts <<- c(seen_maxpts, as.integer(algorithm$maxpts))
			seen_abseps <<- c(seen_abseps, algorithm$abseps)
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_true(is.numeric(adj_direct))
	expect_length(adj_direct, 4L)
	expect_identical(seen_maxpts, rep(100000L, 4L))
	expect_equal(
		seen_abseps,
		vapply(pw4, fetwfe:::.mvtnorm_pval_abseps, numeric(1), m = 4L)
	)
	expect_equal(adj_direct[2], 1)

	# Direct helper emits fetwfe_mvtnorm_tolerance when retry still misses
	ws_direct <- list()
	adj_warn <- testthat::with_mocked_bindings(
		withCallingHandlers(
			fetwfe:::.maxt_adjusted_p_nd(est4, se4, nondeg4, rho4),
			warning = function(w) {
				ws_direct[[length(ws_direct) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			structure(
				0.9,
				error = 2.5e-3,
				msg = "Completion with error > abseps"
			)
		},
		.package = "mvtnorm"
	)
	expect_length(ws_direct, 1L)
	expect_s3_class(ws_direct[[1]], "fetwfe_mvtnorm_tolerance")
	expect_true(grepl(
		"after retry for 4 of 4 adjusted p-values",
		conditionMessage(ws_direct[[1]]),
		fixed = TRUE
	))
	expect_true(all(adj_warn >= pw4))
	expect_true(all(adj_warn <= pmin(1, 4 * pw4)))

	# End-to-end simultaneousCIs() on simulated fit
	panel <- make_sim_panel_579()
	fit <- panel$fit

	# Adjusted p-value pmvnorm retry succeeds at 4x maxpts -> zero warnings
	real_qmvnorm <- mvtnorm::qmvnorm
	retry_maxpts_seen <- integer(0)
	qmv_done <- FALSE
	last_q_n1 <- NA_real_
	first_effect_retried <- FALSE
	testthat::with_mocked_bindings(
		expect_no_warning(simultaneousCIs(fit, family = "event_study")),
		qmvnorm = function(...) {
			out <- real_qmvnorm(...)
			qmv_done <<- TRUE
			last_q_n1 <<- out$quantile
			out
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			out <- real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
			if (qmv_done && !(abs(upper[1] - last_q_n1) < 1e-12)) {
				retry_maxpts_seen <<- c(
					retry_maxpts_seen,
					as.integer(algorithm$maxpts)
				)
				if (!first_effect_retried) {
					first_effect_retried <<- TRUE
					attr(out, "msg") <- "Completion with error > abseps"
					attr(out, "error") <- 2e-3
				}
			}
			out
		},
		.package = "mvtnorm"
	)
	expect_true(first_effect_retried)
	expect_identical(
		max(retry_maxpts_seen),
		fetwfe:::.mvtnorm_retry_maxpts(min(retry_maxpts_seen))
	)

	# Critical-value post-check retry succeeds at 4x maxpts (larger valid
	# retry quantile) -> zero warnings
	crit_retry_maxpts <- integer(0)
	crit_try <- 0L
	q1_retry_val <- NA_real_
	testthat::with_mocked_bindings(
		expect_no_warning(simultaneousCIs(fit, family = "event_study")),
		qmvnorm = function(..., algorithm) {
			crit_try <<- crit_try + 1L
			crit_retry_maxpts <<- c(
				crit_retry_maxpts,
				as.integer(algorithm$maxpts)
			)
			out <- real_qmvnorm(..., algorithm = algorithm)
			if (crit_try == 1L) {
				out$quantile <- out$quantile - 0.05
				q1_retry_val <<- out$quantile
			}
			out
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			out <- real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
			if (
				crit_try == 1L &&
					is.finite(q1_retry_val) &&
					abs(upper[1] - q1_retry_val) < 1e-12
			) {
				attr(out, "msg") <- "Completion with error > abseps"
				attr(out, "error") <- 2e-3
			}
			out
		},
		.package = "mvtnorm"
	)
	expect_identical(crit_try, 2L)
	expect_identical(crit_retry_maxpts[1L], 125000L)
	expect_identical(
		crit_retry_maxpts[2L],
		fetwfe:::.mvtnorm_retry_maxpts(crit_retry_maxpts[1L])
	)

	# Multiple effects persistently miss tolerance -> exactly one aggregated warning
	ws_multi <- list()
	sci_multi <- testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) {
				ws_multi[[length(ws_multi) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			out <- real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
			attr(out, "msg") <- "Completion with error > abseps"
			attr(out, "error") <- 2e-3
			out
		},
		.package = "mvtnorm"
	)
	expect_length(ws_multi, 1L)
	expect_s3_class(ws_multi[[1]], "fetwfe_mvtnorm_tolerance")
	msg_multi <- conditionMessage(ws_multi[[1]])
	expect_false(grepl("simultaneousCIs(): ", msg_multi, fixed = TRUE))
	expect_true(grepl("after retry", msg_multi, fixed = TRUE))
	expect_true(grepl(
		'simultaneousCIs(..., method = "bootstrap")',
		msg_multi,
		fixed = TRUE
	))
	se_impl <- (sci_multi$ci$pointwise_ci_high - sci_multi$ci$estimate) /
		sci_multi$pointwise_critical_value
	nd_mask <- !is.na(sci_multi$adjusted_p_values)
	pw_multi <- 2 *
		stats::pnorm(-abs(sci_multi$ci$estimate[nd_mask] / se_impl[nd_mask]))
	m_multi <- sum(nd_mask)
	expect_gte(m_multi, 2L)
	expect_true(all(
		sci_multi$adjusted_p_values[nd_mask] >= pw_multi * (1 - 1e-6)
	))
	expect_true(all(
		sci_multi$adjusted_p_values[nd_mask] <=
			pmin(1, m_multi * pw_multi) * (1 + 1e-6)
	))

	# qmvnorm() non-Normal message -> retries once at 4x maxpts and reports status
	qmv_maxpts <- integer(0)
	ws_maxiter <- list()
	testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) {
				ws_maxiter[[length(ws_maxiter) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			qmv_maxpts <<- c(qmv_maxpts, as.integer(algorithm$maxpts))
			structure(
				list(quantile = 2.5),
				message = "Maximum number of iterations reached without sufficient accuracy"
			)
		},
		.package = "mvtnorm"
	)
	expect_length(qmv_maxpts, 2L)
	expect_identical(
		qmv_maxpts[2],
		fetwfe:::.mvtnorm_retry_maxpts(qmv_maxpts[1])
	)
	expect_length(ws_maxiter, 1L)
	expect_s3_class(ws_maxiter[[1]], "fetwfe_mvtnorm_tolerance")
	msg_maxiter <- conditionMessage(ws_maxiter[[1]])
	expect_true(grepl(
		"(status: Maximum number of iterations reached without sufficient accuracy)",
		msg_maxiter,
		fixed = TRUE
	))
	expect_false(grepl("estimated error", msg_maxiter, fixed = TRUE))

	# qmvnorm() negative / non-finite quantile with "Normal Completion":
	# falls back to conservative Bonferroni critical value so band is never NA
	# or anti-conservative
	for (bad_q in list(-1, NA_real_, NaN, Inf)) {
		n_qmv_bad <- 0L
		ws_bad <- list()
		sci_bad <- testthat::with_mocked_bindings(
			withCallingHandlers(
				simultaneousCIs(fit, family = "event_study"),
				warning = function(w) {
					ws_bad[[length(ws_bad) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			),
			qmvnorm = function(p, corr, tail, algorithm, ...) {
				n_qmv_bad <<- n_qmv_bad + 1L
				structure(list(quantile = bad_q), message = "Normal Completion")
			},
			.package = "mvtnorm"
		)
		expect_identical(n_qmv_bad, 2L)
		expect_length(ws_bad, 1L)
		expect_s3_class(ws_bad[[1]], "fetwfe_mvtnorm_tolerance")
		expect_true(is.finite(sci_bad$critical_value))
		m_bad <- sum(!is.na(sci_bad$adjusted_p_values))
		expect_equal(
			sci_bad$critical_value,
			stats::qnorm(1 - sci_bad$alpha / (2 * m_bad))
		)
		msg_bad <- conditionMessage(ws_bad[[1]])
		expect_true(grepl(
			"(status: non-finite or negative quantile)",
			msg_bad,
			fixed = TRUE
		))
		expect_false(grepl("Normal Completion", msg_bad, fixed = TRUE))
	}

	# qmvnorm() retry returning a smaller quantile keeps the larger valid first
	# attempt and reports tail-probability deviation
	q_worse_call <- 0L
	ws_worse <- list()
	sci_worse <- testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) {
				ws_worse[[length(ws_worse) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			q_worse_call <<- q_worse_call + 1L
			q_ret <- if (q_worse_call == 1L) 2.4321 else 2.2100
			structure(list(quantile = q_ret), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.4321) < 1e-8) {
				return(structure(
					0.947,
					error = 1.5e-3,
					msg = "Completion with error > abseps"
				))
			}
			if (abs(upper[1] - 2.2100) < 1e-8) {
				return(structure(
					0.930,
					error = 1.5e-3,
					msg = "Completion with error > abseps"
				))
			}
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(q_worse_call, 2L)
	expect_equal(sci_worse$critical_value, 2.4321)
	expect_length(ws_worse, 1L)
	msg_worse <- conditionMessage(ws_worse[[1]])
	expect_true(grepl(
		"after retry for the critical value (tail-probability deviation 3.00e-03 > tolerance 2.00e-03)",
		msg_worse,
		fixed = TRUE
	))
	expect_false(grepl("adjusted p-values", msg_worse, fixed = TRUE))

	# Post-check-only miss with real qmvnorm(): retries qmvnorm() once and warns
	# naming the critical value and not adjusted p-values
	real_qmvnorm <- mvtnorm::qmvnorm
	n_qmv_postonly <- 0L
	last_q_postonly <- NA_real_
	ws_postonly <- list()
	testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) {
				ws_postonly[[length(ws_postonly) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		qmvnorm = function(...) {
			n_qmv_postonly <<- n_qmv_postonly + 1L
			out <- real_qmvnorm(...)
			last_q_postonly <<- out$quantile
			out
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			out <- real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
			if (
				is.finite(last_q_postonly) &&
					abs(upper[1] - last_q_postonly) < 1e-12
			) {
				attr(out, "msg") <- "Completion with error > abseps"
				attr(out, "error") <- 2e-3
			}
			out
		},
		.package = "mvtnorm"
	)
	expect_identical(n_qmv_postonly, 2L)
	expect_length(ws_postonly, 1L)
	expect_s3_class(ws_postonly[[1]], "fetwfe_mvtnorm_tolerance")
	msg_postonly <- conditionMessage(ws_postonly[[1]])
	expect_true(grepl("the critical value", msg_postonly, fixed = TRUE))
	expect_false(grepl("adjusted p-values", msg_postonly, fixed = TRUE))

	# Adjusted p-values do not depend on alpha, and tied effects get identical
	# adjusted p-values
	p_a10 <- simultaneousCIs(
		fit,
		family = "event_study",
		alpha = 0.10
	)$adjusted_p_values
	p_a05 <- simultaneousCIs(
		fit,
		family = "event_study",
		alpha = 0.05
	)$adjusted_p_values
	p_a01 <- simultaneousCIs(
		fit,
		family = "event_study",
		alpha = 0.01
	)$adjusted_p_values
	p_a001 <- simultaneousCIs(
		fit,
		family = "event_study",
		alpha = 0.001
	)$adjusted_p_values
	expect_equal(p_a10, p_a05)
	expect_equal(p_a01, p_a05)
	expect_equal(p_a001, p_a05)

	rho_tie <- matrix(0.4, 3, 3)
	diag(rho_tie) <- 1
	p_tie <- fetwfe:::.with_preserved_rng(
		1L,
		fetwfe:::.maxt_adjusted_p_nd(
			c(2.0, 2.0, 1.0),
			rep(1, 3),
			rep(TRUE, 3),
			rho_tie
		)
	)
	expect_equal(p_tie[1], p_tie[2], tolerance = 1e-12)

	# qmvnorm() retryable post-check failure retries once and succeeds silently
	n_qmv_chk_retry <- 0L
	n_chk_calls <- 0L
	testthat::with_mocked_bindings(
		expect_no_warning(simultaneousCIs(fit, family = "event_study")),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			n_qmv_chk_retry <<- n_qmv_chk_retry + 1L
			structure(list(quantile = 2.4321), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.4321) < 1e-8) {
				n_chk_calls <<- n_chk_calls + 1L
				if (n_chk_calls == 1L) {
					return(structure(
						0.95,
						error = 2e-3,
						msg = "Completion with error > abseps"
					))
				}
				return(structure(0.95, error = 1e-4, msg = "Normal Completion"))
			}
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(n_qmv_chk_retry, 2L)
	expect_identical(n_chk_calls, 2L)

	# Non-retryable post-check status does NOT retry qmvnorm()
	n_qmv_nonretry <- 0L
	ws_nonretry <- list()
	testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) {
				ws_nonretry[[length(ws_nonretry) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		qmvnorm = function(p, corr, tail, algorithm, ...) {
			n_qmv_nonretry <<- n_qmv_nonretry + 1L
			structure(list(quantile = 2.4321), message = "Normal Completion")
		},
		pmvnorm = function(lower, upper, corr, algorithm, ...) {
			if (abs(upper[1] - 2.4321) < 1e-8) {
				return(structure(
					0,
					error = 1,
					msg = "Covariance matrix not positive semidefinite"
				))
			}
			real_pmvnorm(
				lower = lower,
				upper = upper,
				corr = corr,
				algorithm = algorithm,
				...
			)
		},
		.package = "mvtnorm"
	)
	expect_identical(n_qmv_nonretry, 1L)
	expect_length(ws_nonretry, 1L)
	expect_s3_class(ws_nonretry[[1]], "fetwfe_mvtnorm_tolerance")
	msg_nonretry <- conditionMessage(ws_nonretry[[1]])
	expect_true(grepl(
		"(status: Covariance matrix not positive semidefinite)",
		msg_nonretry,
		fixed = TRUE
	))
	expect_false(grepl("after retry", msg_nonretry, fixed = TRUE))
	expect_false(grepl("estimated error", msg_nonretry, fixed = TRUE))
	expect_false(grepl("> abseps", msg_nonretry, fixed = TRUE))
})

# ------------------------------------------------------------------------------
# 5. .fit_band_for_family() routing under warn = 0 and warn = 2
# ------------------------------------------------------------------------------
test_that("fetwfe_mvtnorm_tolerance surfaces under warn = 0 and errors under warn = 2", {
	panel <- make_sim_panel_579()
	sim <- panel$sim
	fit <- panel$fit
	real_pmvnorm <- mvtnorm::pmvnorm
	miss_pmvnorm <- function(lower, upper, corr, algorithm, ...) {
		out <- real_pmvnorm(
			lower = lower,
			upper = upper,
			corr = corr,
			algorithm = algorithm,
			...
		)
		attr(out, "msg") <- "Completion with error > abseps"
		attr(out, "error") <- 2e-3
		out
	}
	anchor <- "Analytic max-T multivariate-normal integration did not meet tolerance"

	# Under options(warn = 0): each route emits exactly one classed warning and
	# still applies the simultaneous band.
	old_w0 <- options(warn = 0)
	on.exit(options(old_w0), add = TRUE)

	testthat::with_mocked_bindings(
		{
			ws_sci <- list()
			withCallingHandlers(
				simultaneousCIs(fit, family = "event_study"),
				warning = function(w) {
					ws_sci[[length(ws_sci) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_sci, 1L)
			expect_s3_class(ws_sci[[1]], "fetwfe_mvtnorm_tolerance")

			ws_es <- list()
			es_w <- withCallingHandlers(
				eventStudy(fit),
				warning = function(w) {
					ws_es[[length(ws_es) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_es, 1L)
			expect_s3_class(ws_es[[1]], "fetwfe_mvtnorm_tolerance")
			expect_true(isTRUE(attr(es_w, "band_applied")))

			ws_pr <- list()
			withCallingHandlers(
				capture.output(print(fit)),
				warning = function(w) {
					ws_pr[[length(ws_pr) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_pr, 1L)
			expect_s3_class(ws_pr[[1]], "fetwfe_mvtnorm_tolerance")

			ws_sum <- list()
			withCallingHandlers(
				capture.output(print(summary(fit))),
				warning = function(w) {
					ws_sum[[length(ws_sum) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_sum, 1L)
			expect_s3_class(ws_sum[[1]], "fetwfe_mvtnorm_tolerance")

			ws_fet <- list()
			fit_w <- withCallingHandlers(
				fetwfeWithSimulatedData(sim),
				warning = function(w) {
					ws_fet[[length(ws_fet) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_fet, 1L)
			expect_s3_class(ws_fet[[1]], "fetwfe_mvtnorm_tolerance")
			expect_true(isTRUE(fit_w$catt_band_applied))

			ws_et <- list()
			et_w <- withCallingHandlers(
				etwfeWithSimulatedData(sim),
				warning = function(w) {
					ws_et[[length(ws_et) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_et, 1L)
			expect_s3_class(ws_et[[1]], "fetwfe_mvtnorm_tolerance")
			expect_true(isTRUE(et_w$catt_band_applied))
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)

	# Under options(warn = 2): bare tryCatch() on every route errors loudly
	# rather than degrading silently to pointwise.
	options(warn = 2)
	testthat::with_mocked_bindings(
		{
			for (expr_call in list(
				quote(eventStudy(fit)),
				quote(capture.output(print(fit))),
				quote(capture.output(print(summary(fit)))),
				quote(fetwfeWithSimulatedData(sim)),
				quote(etwfeWithSimulatedData(sim))
			)) {
				err <- tryCatch(eval(expr_call), error = function(e) e)
				expect_s3_class(err, "error")
				expect_true(grepl(anchor, conditionMessage(err), fixed = TRUE))
			}
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)
})

test_that("plot(type = 'event_study') surfaces and escalates fetwfe_mvtnorm_tolerance (#579)", {
	skip_if_not_installed("ggplot2")
	panel <- make_sim_panel_579()
	fit <- panel$fit
	real_pmvnorm <- mvtnorm::pmvnorm
	miss_pmvnorm <- function(lower, upper, corr, algorithm, ...) {
		out <- real_pmvnorm(
			lower = lower,
			upper = upper,
			corr = corr,
			algorithm = algorithm,
			...
		)
		attr(out, "msg") <- "Completion with error > abseps"
		attr(out, "error") <- 2e-3
		out
	}
	anchor <- "Analytic max-T multivariate-normal integration did not meet tolerance"

	old_w <- options(warn = 0)
	on.exit(options(old_w), add = TRUE)

	testthat::with_mocked_bindings(
		{
			ws_plot <- list()
			withCallingHandlers(
				plot(fit, type = "event_study"),
				warning = function(w) {
					ws_plot[[length(ws_plot) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws_plot, 1L)
			expect_s3_class(ws_plot[[1]], "fetwfe_mvtnorm_tolerance")
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)

	options(warn = 2)
	testthat::with_mocked_bindings(
		{
			err <- tryCatch(
				plot(fit, type = "event_study"),
				error = function(e) e
			)
			expect_s3_class(err, "error")
			expect_true(grepl(anchor, conditionMessage(err), fixed = TRUE))
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)
})

test_that("high-dimensional print() muffles #433 while surfacing/escalating #579", {
	sim_hd <- simulateData(
		genCoefs(
			G = 3,
			T = 5,
			d = 20,
			density = 0.08,
			eff_size = 6,
			seed = 11L
		),
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1001L
	)
	fit_hd <- betwfeWithSimulatedData(sim_hd)

	real_pmvnorm <- mvtnorm::pmvnorm
	miss_pmvnorm <- function(lower, upper, corr, algorithm, ...) {
		out <- real_pmvnorm(
			lower = lower,
			upper = upper,
			corr = corr,
			algorithm = algorithm,
			...
		)
		attr(out, "msg") <- "Completion with error > abseps"
		attr(out, "error") <- 2e-3
		out
	}
	anchor <- "Analytic max-T multivariate-normal integration did not meet tolerance"

	old_w <- options(warn = 0)
	on.exit(options(old_w), add = TRUE)

	testthat::with_mocked_bindings(
		{
			ws_hd <- list()
			withCallingHandlers(
				capture.output(print(fit_hd)),
				warning = function(w) {
					ws_hd[[length(ws_hd) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			n_433 <- sum(vapply(
				ws_hd,
				function(w) inherits(w, "fetwfe_highdim_postselection_band"),
				logical(1)
			))
			n_579 <- sum(vapply(
				ws_hd,
				function(w) inherits(w, "fetwfe_mvtnorm_tolerance"),
				logical(1)
			))
			expect_identical(n_433, 0L)
			expect_identical(n_579, 1L)
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)

	options(warn = 2)
	testthat::with_mocked_bindings(
		{
			err <- tryCatch(
				capture.output(print(fit_hd)),
				error = function(e) e
			)
			expect_s3_class(err, "error")
			expect_true(grepl(anchor, conditionMessage(err), fixed = TRUE))
		},
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)
})

# ------------------------------------------------------------------------------
# 6. Determinism and .Random.seed preservation across all paths
# ------------------------------------------------------------------------------
test_that("simultaneousCIs() preserves .Random.seed and is ambient-seed deterministic (#579)", {
	panel <- make_sim_panel_579()
	fit <- panel$fit
	real_pmvnorm <- mvtnorm::pmvnorm
	miss_pmvnorm <- function(lower, upper, corr, algorithm, ...) {
		out <- real_pmvnorm(
			lower = lower,
			upper = upper,
			corr = corr,
			algorithm = algorithm,
			...
		)
		attr(out, "msg") <- "Completion with error > abseps"
		attr(out, "error") <- 2e-3
		out
	}

	# Normal path
	set.seed(123L)
	seed_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	invisible(simultaneousCIs(fit, family = "event_study"))
	expect_identical(
		get(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
		seed_before
	)

	# Retry / warning path
	old_w <- options(warn = 0)
	on.exit(options(old_w), add = TRUE)
	set.seed(123L)
	seed_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	testthat::with_mocked_bindings(
		withCallingHandlers(
			simultaneousCIs(fit, family = "event_study"),
			warning = function(w) invokeRestart("muffleWarning")
		),
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)
	expect_identical(
		get(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
		seed_before
	)

	# options(warn = 2) error path
	options(warn = 2)
	set.seed(123L)
	seed_before <- get(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
	err <- testthat::with_mocked_bindings(
		tryCatch(
			simultaneousCIs(fit, family = "event_study"),
			error = function(e) e
		),
		pmvnorm = miss_pmvnorm,
		.package = "mvtnorm"
	)
	expect_s3_class(err, "error")
	expect_identical(
		get(".Random.seed", envir = .GlobalEnv, inherits = FALSE),
		seed_before
	)
	options(old_w)

	# Determinism across two distinct ambient seeds (expect_equal, not identical)
	set.seed(111L)
	sci_111 <- simultaneousCIs(fit, family = "event_study")
	set.seed(999L)
	sci_999 <- simultaneousCIs(fit, family = "event_study")
	expect_equal(sci_111, sci_999)
})
