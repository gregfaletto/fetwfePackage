# Direct unit tests and dispatch-wiring checks for the stage-11 helpers
# extracted from `.simultaneous_cis_impl()` (#614).

library(testthat)
library(fetwfe)

test_that(".simultaneous_cis_analytic_gaussian() computes tight max-T band and preserves RNG (#614)", {
	Sigma_1 <- matrix(
		c(1.0, 0.6, 0.3, 0.6, 1.2, 0.5, 0.3, 0.5, 0.9),
		nrow = 3L,
		ncol = 3L
	)
	Sigma_2 <- diag(c(0.2, 0.1, 0.3))
	Sigma <- Sigma_1 + Sigma_2
	expected_ses <- sqrt(diag(Sigma))
	estimates <- c(1.4, -2.1, 2.5)
	K <- 3L
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)
	bonferroni_crit <- stats::qnorm(1 - alpha / (2 * K))
	var_ref <- 1.0
	w2 <- rep(1.0, K)

	# Caller .Random.seed is preserved and output does not depend on ambient RNG.
	set.seed(111L)
	seed_111 <- .GlobalEnv$.Random.seed
	res_111 <- fetwfe:::.simultaneous_cis_analytic_gaussian(
		Sigma_1 = Sigma_1,
		Sigma_2 = Sigma_2,
		estimates = estimates,
		K = K,
		alpha = alpha,
		pointwise_crit = pointwise_crit,
		var_ref = var_ref,
		w2 = w2
	)
	expect_identical(.GlobalEnv$.Random.seed, seed_111)

	set.seed(999L)
	seed_999 <- .GlobalEnv$.Random.seed
	res_999 <- fetwfe:::.simultaneous_cis_analytic_gaussian(
		Sigma_1 = Sigma_1,
		Sigma_2 = Sigma_2,
		estimates = estimates,
		K = K,
		alpha = alpha,
		pointwise_crit = pointwise_crit,
		var_ref = var_ref,
		w2 = w2
	)
	expect_identical(.GlobalEnv$.Random.seed, seed_999)
	expect_equal(res_111$ses, res_999$ses)
	expect_equal(res_111$crit, res_999$crit)
	expect_equal(res_111$adjusted_p_values, res_999$adjusted_p_values)

	expect_named(res_111, c("ses", "crit", "adjusted_p_values"))
	expect_equal(res_111$ses, expected_ses)
	expect_true(pointwise_crit < res_111$crit)
	expect_true(res_111$crit < bonferroni_crit)

	pw_p <- 2 * stats::pnorm(-abs(estimates / expected_ses))
	expect_true(all(res_111$adjusted_p_values > pw_p))
	expect_true(all(res_111$adjusted_p_values < pmin(1, K * pw_p)))

	# Direct reference evaluation via .with_preserved_rng(1L, ...).
	rho <- stats::cov2cor(Sigma)
	maxpts <- fetwfe:::.mvtnorm_maxpts(K)
	crit_abseps <- fetwfe:::.mvtnorm_crit_abseps(alpha, K)
	crit_maxpts <- if (K < 8L && crit_abseps < 1e-3) {
		fetwfe:::.mvtnorm_retry_maxpts(maxpts)
	} else {
		maxpts
	}
	ref <- fetwfe:::.with_preserved_rng(1L, {
		c_out <- fetwfe:::.mvtnorm_qmvnorm_with_retry(
			alpha = alpha,
			corr = rho,
			maxpts = crit_maxpts,
			abseps = crit_abseps
		)
		p_out <- fetwfe:::.maxt_adjusted_p_nd_core(
			estimates = estimates,
			ses = expected_ses,
			nondeg = rep(TRUE, K),
			rho = rho
		)
		list(crit = c_out$crit, adjusted_p_values = p_out$adjusted_p_values)
	})
	expect_equal(res_111$crit, ref$crit)
	expect_equal(res_111$adjusted_p_values, ref$adjusted_p_values)
})

test_that(".simultaneous_cis_analytic_gaussian() handles degenerate sub-families, invalid corr, fallback clamp, and floor warning (#614)", {
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)

	# (b) sum(nondeg) == 1L: pointwise crit, pointwise Wald p-value on lone
	# non-degenerate entry, NA_real_ on degenerate entry.
	Sigma_1_one <- diag(c(0.8, 0.0))
	Sigma_2_one <- diag(c(0.2, 0.0))
	estimates_one <- c(1.5, 0.3)
	expected_ses_one <- sqrt(diag(Sigma_1_one + Sigma_2_one))
	res_one <- fetwfe:::.simultaneous_cis_analytic_gaussian(
		Sigma_1 = Sigma_1_one,
		Sigma_2 = Sigma_2_one,
		estimates = estimates_one,
		K = 2L,
		alpha = alpha,
		pointwise_crit = pointwise_crit,
		var_ref = 1.0,
		w2 = c(1.0, 1.0)
	)
	expect_equal(res_one$ses, expected_ses_one)
	expect_identical(res_one$crit, pointwise_crit)
	expect_equal(
		res_one$adjusted_p_values[1L],
		2 * stats::pnorm(-abs(estimates_one[1L] / expected_ses_one[1L]))
	)
	expect_identical(res_one$adjusted_p_values[2L], NA_real_)

	# (c) sum(nondeg) == 0L: all degenerate.
	res_zero <- fetwfe:::.simultaneous_cis_analytic_gaussian(
		Sigma_1 = matrix(0.0, 2L, 2L),
		Sigma_2 = matrix(0.0, 2L, 2L),
		estimates = c(0.1, -0.2),
		K = 2L,
		alpha = alpha,
		pointwise_crit = pointwise_crit,
		var_ref = 1.0,
		w2 = c(1.0, 1.0)
	)
	expect_equal(res_zero$ses, c(0.0, 0.0))
	expect_identical(res_zero$crit, pointwise_crit)
	expect_identical(res_zero$adjusted_p_values, rep(NA_real_, 2L))

	# (d) Invalid correlation matrix guard (|rho| > 1 + 1e-8).
	expect_error(
		fetwfe:::.simultaneous_cis_analytic_gaussian(
			Sigma_1 = matrix(c(1.0, 5.0, 5.0, 1.0), 2L, 2L),
			Sigma_2 = matrix(0.0, 2L, 2L),
			estimates = c(1.0, 1.0),
			K = 2L,
			alpha = alpha,
			pointwise_crit = pointwise_crit,
			var_ref = 1.0,
			w2 = c(1.0, 1.0)
		),
		"invalid correlation matrix",
		fixed = TRUE
	)

	# (e) Non-finite qmvnorm() fallback to bonferroni_crit_nd on K = 3 with
	# sum(nondeg) == 2L, plus fetwfe_mvtnorm_tolerance warning.
	Sigma_1_fb <- matrix(
		c(1.0, 0.4, 0.0, 0.4, 1.0, 0.0, 0.0, 0.0, 0.0),
		nrow = 3L,
		ncol = 3L
	)
	Sigma_2_fb <- diag(c(0.1, 0.2, 0.0))
	bonf_nd <- stats::qnorm(1 - alpha / 4)
	bonf_all <- stats::qnorm(1 - alpha / 6)
	expect_false(isTRUE(all.equal(bonf_nd, bonf_all)))

	res_fb <- NULL
	testthat::with_mocked_bindings(
		expect_warning(
			res_fb <- fetwfe:::.simultaneous_cis_analytic_gaussian(
				Sigma_1 = Sigma_1_fb,
				Sigma_2 = Sigma_2_fb,
				estimates = c(1.2, -1.5, 0.2),
				K = 3L,
				alpha = alpha,
				pointwise_crit = pointwise_crit,
				var_ref = 1.0,
				w2 = rep(1.0, 3L)
			),
			class = "fetwfe_mvtnorm_tolerance"
		),
		.mvtnorm_qmvnorm_with_retry = function(alpha, corr, maxpts, abseps) {
			list(
				crit = NA_real_,
				crit_diag = list(
					missed = TRUE,
					retried = TRUE,
					dev = NA_real_,
					dev_tol = 1e-3,
					error = NA_real_,
					abseps = abseps,
					msg = "non-finite or negative quantile"
				)
			)
		},
		.package = "fetwfe"
	)
	expect_identical(res_fb$crit, bonf_nd)
	expect_identical(res_fb$adjusted_p_values[3L], NA_real_)

	# (f) Negative diagonal on Sigma_1 + Sigma_2 emits anchored #470 floor warning.
	ws <- list()
	res_fl <- withCallingHandlers(
		fetwfe:::.simultaneous_cis_analytic_gaussian(
			Sigma_1 = diag(c(1.0, -1e-6)),
			Sigma_2 = matrix(0.0, 2L, 2L),
			estimates = c(1.0, 0.5),
			K = 2L,
			alpha = alpha,
			pointwise_crit = pointwise_crit,
			var_ref = 1.0,
			w2 = c(1.0, 1.0)
		),
		warning = function(w) {
			ws[[length(ws) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	)
	expect_length(ws, 1L)
	expect_s3_class(ws[[1L]], "fetwfe_negative_variance_floored")
	msg <- conditionMessage(ws[[1L]])
	expect_true(grepl("site 'simultaneous_cis_impl/Sigma'", msg, fixed = TRUE))
	expect_false(grepl(
		"site 'simultaneous_cis_impl/Sigma_1'",
		msg,
		fixed = TRUE
	))
	expect_equal(res_fl$ses, c(1.0, 0.0))
})

test_that(".simultaneous_cis_analytic_conservative() computes Cauchy-Schwarz Bonferroni band and floor warning (#614)", {
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)

	# (a) K > 1 with positive Sigma_1 and Sigma_2 diagonals.
	Sigma_1 <- matrix(
		c(0.7, 0.2, 0.1, 0.2, 1.2, 0.2, 0.1, 0.2, 0.4),
		nrow = 3L,
		ncol = 3L
	)
	Sigma_2 <- diag(c(0.1, 0.3, 0.25))
	estimates <- c(1.2, -1.8, 0.9)
	K <- 3L
	bonferroni_crit <- stats::qnorm(1 - alpha / (2 * K))
	expected_ses <- sqrt(diag(Sigma_1)) + sqrt(diag(Sigma_2))

	expect_message(
		res <- fetwfe:::.simultaneous_cis_analytic_conservative(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
			estimates = estimates,
			K = K,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonferroni_crit,
			var_ref = 1.0,
			w2 = rep(1.0, K)
		),
		"se_type = 'conservative'",
		fixed = TRUE
	)
	expect_named(res, c("ses", "crit", "adjusted_p_values"))
	expect_equal(res$ses, expected_ses)
	expect_identical(res$crit, bonferroni_crit)
	expect_equal(
		res$adjusted_p_values,
		pmin(1, K * 2 * stats::pnorm(-abs(estimates / expected_ses)))
	)

	# (b) K == 1L selects pointwise_crit even when bonferroni_crit differs.
	expect_message(
		res_1 <- fetwfe:::.simultaneous_cis_analytic_conservative(
			Sigma_1 = matrix(0.5, 1L, 1L),
			Sigma_2 = matrix(0.2, 1L, 1L),
			estimates = 1.0,
			K = 1L,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = pointwise_crit + 1.0,
			var_ref = 1.0,
			w2 = 1.0
		),
		"se_type = 'conservative'",
		fixed = TRUE
	)
	expect_identical(res_1$crit, pointwise_crit)

	# (c) Degenerate zero-variance effect alongside non-degenerate effect.
	Sigma_1_deg <- diag(c(0.6, 0.0))
	Sigma_2_deg <- diag(c(0.2, 0.0))
	estimates_deg <- c(1.1, 0.4)
	expected_ses_deg <- sqrt(diag(Sigma_1_deg)) + sqrt(diag(Sigma_2_deg))
	bonf_2 <- stats::qnorm(1 - alpha / 4)

	res_deg <- suppressMessages(
		fetwfe:::.simultaneous_cis_analytic_conservative(
			Sigma_1 = Sigma_1_deg,
			Sigma_2 = Sigma_2_deg,
			estimates = estimates_deg,
			K = 2L,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonf_2,
			var_ref = 1.0,
			w2 = c(1.0, 1.0)
		)
	)
	expect_equal(res_deg$ses, expected_ses_deg)
	expect_equal(
		res_deg$adjusted_p_values[1L],
		pmin(
			1,
			2L *
				2 *
				stats::pnorm(-abs(estimates_deg[1L] / expected_ses_deg[1L]))
		)
	)
	expect_identical(res_deg$adjusted_p_values[2L], NA_real_)

	# (d) Negative Sigma_1 diagonal emits anchored #470 floor warning.
	ws <- list()
	res_fl <- suppressMessages(withCallingHandlers(
		fetwfe:::.simultaneous_cis_analytic_conservative(
			Sigma_1 = diag(c(0.8, -1e-6)),
			Sigma_2 = diag(c(0.1, 0.0)),
			estimates = c(1.0, 0.5),
			K = 2L,
			pointwise_crit = pointwise_crit,
			bonferroni_crit = bonf_2,
			var_ref = 1.0,
			w2 = c(1.0, 1.0)
		),
		warning = function(w) {
			ws[[length(ws) + 1L]] <<- w
			invokeRestart("muffleWarning")
		}
	))
	expect_length(ws, 1L)
	expect_s3_class(ws[[1L]], "fetwfe_negative_variance_floored")
	msg <- conditionMessage(ws[[1L]])
	expect_true(grepl(
		"site 'simultaneous_cis_impl/Sigma_1'",
		msg,
		fixed = TRUE
	))
	expect_false(grepl("site 'simultaneous_cis_impl/Sigma'", msg, fixed = TRUE))
	expect_equal(res_fl$ses, c(sqrt(0.8) + sqrt(0.1), 0.0))
})

test_that(".simultaneous_cis_impl() dispatches all stage-11 (se_type, indep_counts_used) truth-table cells (#614)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		density = 0.5,
		eff_size = 1.5,
		d = 1,
		seed = 614L
	)
	sim <- simulateData(
		coefs,
		N = 90,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 614L
	)

	# Explicit sig_eps_sq / sig_eps_c_sq avoids lme4::lmer() on every arm.
	fit_def <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		indep_counts = NA,
		se_type = "default",
		ci_type = "pointwise"
	)
	fit_def_indep <- fetwfeWithSimulatedData(
		sim,
		se_type = "default",
		ci_type = "pointwise"
	)
	fit_clu <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		indep_counts = NA,
		se_type = "cluster",
		ci_type = "pointwise"
	)
	fit_con_indep <- fetwfeWithSimulatedData(
		sim,
		se_type = "conservative",
		ci_type = "pointwise"
	)
	fit_con_same <- fetwfe(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		covs = sim$covs,
		response = sim$response,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		indep_counts = NA,
		se_type = "conservative",
		ci_type = "pointwise"
	)

	expect_false(isTRUE(fit_def$indep_counts_used))
	expect_true(isTRUE(fit_def_indep$indep_counts_used))
	expect_false(isTRUE(fit_clu$indep_counts_used))
	expect_true(isTRUE(fit_con_indep$indep_counts_used))
	expect_false(isTRUE(fit_con_same$indep_counts_used))

	# Unmocked event_study value checks paired with the sentinel-offset mock.
	sc_def <- simultaneousCIs(fit_def, family = "event_study")
	sc_def_indep <- simultaneousCIs(fit_def_indep, family = "event_study")
	sc_clu <- simultaneousCIs(fit_clu, family = "event_study")
	sc_con_indep <- simultaneousCIs(fit_con_indep, family = "event_study")
	expect_message(
		sc_con_same <- simultaneousCIs(fit_con_same, family = "event_study"),
		"se_type = 'conservative'",
		fixed = TRUE
	)

	implied_se <- function(sc) {
		(sc$ci$pointwise_ci_high - sc$ci$pointwise_ci_low) /
			(2 * sc$pointwise_critical_value)
	}
	se_def <- implied_se(sc_def)
	se_def_indep <- implied_se(sc_def_indep)
	se_clu <- implied_se(sc_clu)
	se_con_indep <- implied_se(sc_con_indep)
	se_con_same <- implied_se(sc_con_same)

	expect_true(nrow(sc_def$ci) > 1L)
	expect_true(any(se_con_same > se_def + 1e-6))
	expect_identical(
		sc_con_same$critical_value,
		sc_con_same$bonferroni_critical_value
	)
	expect_true(
		sc_con_indep$critical_value < sc_con_indep$bonferroni_critical_value
	)
	expect_true(
		sc_def_indep$critical_value < sc_def_indep$bonferroni_critical_value
	)

	# Behavioral sentinel offsets on both crit and ses verify dispatch wiring.
	orig_gauss <- fetwfe:::.simultaneous_cis_analytic_gaussian
	orig_cons <- fetwfe:::.simultaneous_cis_analytic_conservative
	counts <- new.env(parent = emptyenv())

	run_mocked <- function(fit) {
		counts$gauss <- 0L
		counts$cons <- 0L
		testthat::with_mocked_bindings(
			suppressMessages(simultaneousCIs(fit, family = "event_study")),
			.simultaneous_cis_analytic_gaussian = function(...) {
				counts$gauss <- counts$gauss + 1L
				out <- orig_gauss(...)
				out$crit <- out$crit + 100
				out$ses <- out$ses + 10
				out
			},
			.simultaneous_cis_analytic_conservative = function(...) {
				counts$cons <- counts$cons + 1L
				out <- orig_cons(...)
				out$crit <- out$crit + 200
				out$ses <- out$ses + 20
				out
			},
			.package = "fetwfe"
		)
	}

	# Arm 1: FALSE || TRUE (se_type = "default", indep_counts = NA) -> Gaussian.
	m_def <- run_mocked(fit_def)
	expect_identical(counts$gauss, 1L)
	expect_identical(counts$cons, 0L)
	expect_equal(m_def$critical_value, sc_def$critical_value + 100)
	expect_equal(implied_se(m_def), se_def + 10)

	# Arm 2: TRUE || TRUE (se_type = "default", indep_counts supplied) -> Gaussian.
	m_def_indep <- run_mocked(fit_def_indep)
	expect_identical(counts$gauss, 1L)
	expect_identical(counts$cons, 0L)
	expect_equal(m_def_indep$critical_value, sc_def_indep$critical_value + 100)
	expect_equal(implied_se(m_def_indep), se_def_indep + 10)

	# Arm 3: FALSE || TRUE (se_type = "cluster", indep_counts = NA) -> Gaussian.
	m_clu <- run_mocked(fit_clu)
	expect_identical(counts$gauss, 1L)
	expect_identical(counts$cons, 0L)
	expect_equal(m_clu$critical_value, sc_clu$critical_value + 100)
	expect_equal(implied_se(m_clu), se_clu + 10)

	# Arm 4: TRUE || FALSE (se_type = "conservative", indep_counts supplied) -> Gaussian.
	m_con_indep <- run_mocked(fit_con_indep)
	expect_identical(counts$gauss, 1L)
	expect_identical(counts$cons, 0L)
	expect_equal(m_con_indep$critical_value, sc_con_indep$critical_value + 100)
	expect_equal(implied_se(m_con_indep), se_con_indep + 10)

	# Arm 5: FALSE || FALSE (se_type = "conservative", indep_counts = NA) -> Conservative.
	m_con_same <- run_mocked(fit_con_same)
	expect_identical(counts$gauss, 0L)
	expect_identical(counts$cons, 1L)
	expect_equal(m_con_same$critical_value, sc_con_same$critical_value + 200)
	expect_equal(implied_se(m_con_same), se_con_same + 20)
})
