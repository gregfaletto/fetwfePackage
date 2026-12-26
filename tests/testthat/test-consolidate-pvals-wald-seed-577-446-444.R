# Direct unit and wiring tests for consolidated p-values (#577), Wald CIs
# (#446), and silent seed clipping (#444).

.consolidate_fixture <- function() {
	set.seed(577446)
	coefs <- genCoefs(
		G = 3,
		T = 5,
		density = 0.7,
		eff_size = 1.0,
		d = 2,
		seed = 577446
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		guarantee_rank_condition = TRUE,
		seed = 577446
	)
	fit <- fetwfeWithSimulatedData(
		sim,
		ci_type = "pointwise",
		lambda_selection = "bic"
	)
	list(sim = sim, fit = fit)
}

test_that(".wald_ci_bounds handles scalar, vector, alpha, NA, zero, named, and empty inputs", {
	z95 <- stats::qnorm(0.975)
	z90 <- stats::qnorm(0.95)
	z99 <- stats::qnorm(0.995)

	b_scalar <- fetwfe:::.wald_ci_bounds(1.5, 0.25, alpha = 0.05)
	expect_identical(names(b_scalar), c("ci_low", "ci_high"))
	expect_equal(b_scalar$ci_low, 1.5 - z95 * 0.25, tolerance = 1e-12)
	expect_equal(b_scalar$ci_high, 1.5 + z95 * 0.25, tolerance = 1e-12)

	est <- c(a = 1.2, b = -0.4, c = 0.0, d = 2.0, e = 0.5)
	ses <- c(a = 0.3, b = 0.0, c = NA_real_, d = 0.5, e = 0.2)
	b_vec <- fetwfe:::.wald_ci_bounds(est, ses, alpha = 0.10)
	expect_identical(names(b_vec$ci_low), names(est))
	expect_identical(names(b_vec$ci_high), names(est))
	expect_equal(
		b_vec$ci_low[c(1L, 4L, 5L)],
		est[c(1L, 4L, 5L)] - z90 * ses[c(1L, 4L, 5L)],
		tolerance = 1e-12
	)
	expect_equal(
		b_vec$ci_high[c(1L, 4L, 5L)],
		est[c(1L, 4L, 5L)] + z90 * ses[c(1L, 4L, 5L)],
		tolerance = 1e-12
	)
	expect_equal(b_vec$ci_low[2L], est[2L], tolerance = 1e-12)
	expect_equal(b_vec$ci_high[2L], est[2L], tolerance = 1e-12)
	expect_true(is.na(b_vec$ci_low[3L]))
	expect_true(is.na(b_vec$ci_high[3L]))

	b_log_na <- fetwfe:::.wald_ci_bounds(1.0, NA, alpha = 0.01)
	expect_true(is.double(b_log_na$ci_low) && is.na(b_log_na$ci_low))
	expect_true(is.double(b_log_na$ci_high) && is.na(b_log_na$ci_high))

	b_99 <- fetwfe:::.wald_ci_bounds(c(0.5, -1.0), c(0.1, 0.2), alpha = 0.01)
	expect_equal(
		b_99$ci_low,
		c(0.5, -1.0) - z99 * c(0.1, 0.2),
		tolerance = 1e-12
	)
	expect_equal(
		b_99$ci_high,
		c(0.5, -1.0) + z99 * c(0.1, 0.2),
		tolerance = 1e-12
	)

	b_empty <- fetwfe:::.wald_ci_bounds(numeric(0), numeric(0), alpha = 0.05)
	expect_identical(b_empty$ci_low, numeric(0))
	expect_identical(b_empty$ci_high, numeric(0))
})

test_that(".clip_seed_to_int_max clips silently at .Machine$integer.max", {
	s_small <- fetwfe:::.clip_seed_to_int_max(as.numeric(60L) * as.numeric(5L))
	expect_true(is.integer(s_small))
	expect_identical(s_small, 300L)

	s_exact <- fetwfe:::.clip_seed_to_int_max(as.numeric(.Machine$integer.max))
	expect_true(is.integer(s_exact))
	expect_identical(s_exact, .Machine$integer.max)

	expect_no_warning({
		s_plus1 <- fetwfe:::.clip_seed_to_int_max(
			as.numeric(.Machine$integer.max) + 1
		)
		s_over <- fetwfe:::.clip_seed_to_int_max(
			as.numeric(1e5) * as.numeric(1e5)
		)
	})
	expect_true(is.integer(s_plus1))
	expect_identical(s_plus1, 2147483647L)
	expect_true(is.integer(s_over))
	expect_identical(s_over, 2147483647L)
})

test_that(".assemble_event_study_df guards missing z when bounds are omitted", {
	msg <- ".assemble_event_study_df(): `z` must be supplied"
	expect_error(
		fetwfe:::.assemble_event_study_df(
			event_times = 0:1,
			n_cohorts = c(2L, 1L),
			estimates = c(0.5, -0.2),
			ses = c(0.1, 0.2),
			band_applied = FALSE
		),
		msg,
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assemble_event_study_df(
			event_times = 0:1,
			n_cohorts = c(2L, 1L),
			estimates = c(0.5, -0.2),
			ses = c(0.1, 0.2),
			ci_low = NULL,
			ci_high = c(0.7, 0.2),
			band_applied = FALSE
		),
		msg,
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assemble_event_study_df(
			event_times = 0:1,
			n_cohorts = c(2L, 1L),
			estimates = c(0.5, -0.2),
			ses = c(0.1, 0.2),
			ci_low = c(0.3, -0.6),
			ci_high = NULL,
			band_applied = FALSE
		),
		msg,
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.assemble_event_study_df(
			event_times = integer(0),
			n_cohorts = integer(0),
			estimates = numeric(0),
			ses = numeric(0),
			band_applied = FALSE
		),
		msg,
		fixed = TRUE
	)

	empty_ok <- fetwfe:::.assemble_event_study_df(
		event_times = integer(0),
		n_cohorts = integer(0),
		estimates = numeric(0),
		ses = numeric(0),
		z = NULL,
		ci_low = numeric(0),
		ci_high = numeric(0),
		band_applied = FALSE
	)
	expect_identical(nrow(empty_ok), 0L)

	z_ok <- fetwfe:::.assemble_event_study_df(
		event_times = 0:1,
		n_cohorts = c(2L, 1L),
		estimates = c(0.5, -0.2),
		ses = c(0.1, 0.2),
		z = stats::qnorm(0.975),
		band_applied = FALSE
	)
	expect_equal(
		z_ok$ci_low,
		c(0.5, -0.2) - stats::qnorm(0.975) * c(0.1, 0.2),
		tolerance = 1e-12
	)
	expect_equal(
		z_ok$ci_high,
		c(0.5, -0.2) + stats::qnorm(0.975) * c(0.1, 0.2),
		tolerance = 1e-12
	)
})

test_that(".simultaneous_cis_analytic_gaussian single-nondeg branch routes through .compute_p_values", {
	Sigma_1 <- diag(c(0.04, 0))
	Sigma_2 <- diag(c(0, 0))
	estimates <- c(0.4, 0)
	pw_crit <- stats::qnorm(0.975)

	res <- fetwfe:::.simultaneous_cis_analytic_gaussian(
		Sigma_1 = Sigma_1,
		Sigma_2 = Sigma_2,
		estimates = estimates,
		K = 2L,
		alpha = 0.05,
		pointwise_crit = pw_crit,
		var_ref = 0.04,
		w2 = c(1, 1)
	)
	expect_equal(
		res$adjusted_p_values[1L],
		2 * stats::pnorm(-abs(0.4 / 0.2)),
		tolerance = 1e-12
	)
	expect_true(
		is.na(res$adjusted_p_values[2L]) && !is.nan(res$adjusted_p_values[2L])
	)

	res_mock <- testthat::with_mocked_bindings(
		.compute_p_values = function(estimates, ses) {
			rep(0.42, length(estimates))
		},
		fetwfe:::.simultaneous_cis_analytic_gaussian(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
			estimates = estimates,
			K = 2L,
			alpha = 0.05,
			pointwise_crit = pw_crit,
			var_ref = 0.04,
			w2 = c(1, 1)
		),
		.package = "fetwfe"
	)
	expect_equal(res_mock$adjusted_p_values[1L], 0.42, tolerance = 1e-12)
	expect_true(is.na(res_mock$adjusted_p_values[2L]))
})

test_that(".simultaneous_cis_analytic_conservative routes through .compute_p_values and preserves degeneracy mask", {
	Sigma_1 <- diag(c(0.04, 0.09))
	Sigma_2 <- diag(c(0, 0))
	estimates <- c(0.6, 0.3)
	pw_crit <- stats::qnorm(0.975)
	bonf_crit <- stats::qnorm(1 - 0.05 / 4)

	res <- suppressMessages(fetwfe:::.simultaneous_cis_analytic_conservative(
		Sigma_1 = Sigma_1,
		Sigma_2 = Sigma_2,
		estimates = estimates,
		K = 2L,
		pointwise_crit = pw_crit,
		bonferroni_crit = bonf_crit,
		var_ref = 0.09,
		w2 = c(1, 1)
	))
	expected_p <- pmin(1, 2 * 2 * stats::pnorm(-abs(estimates / c(0.2, 0.3))))
	expect_equal(res$adjusted_p_values, expected_p, tolerance = 1e-12)

	res_mock <- suppressMessages(testthat::with_mocked_bindings(
		.compute_p_values = function(estimates, ses) {
			rep(0.13, length(estimates))
		},
		fetwfe:::.simultaneous_cis_analytic_conservative(
			Sigma_1 = Sigma_1,
			Sigma_2 = Sigma_2,
			estimates = estimates,
			K = 2L,
			pointwise_crit = pw_crit,
			bonferroni_crit = bonf_crit,
			var_ref = 0.09,
			w2 = c(1, 1)
		),
		.package = "fetwfe"
	))
	expect_equal(res_mock$adjusted_p_values, c(0.26, 0.26), tolerance = 1e-12)

	# Degenerate 0 / 0 entry stays NA_real_, not NaN.
	res_deg <- suppressMessages(fetwfe:::.simultaneous_cis_analytic_conservative(
		Sigma_1 = diag(c(0.04, 0)),
		Sigma_2 = diag(c(0, 0)),
		estimates = c(0.6, 0),
		K = 2L,
		pointwise_crit = pw_crit,
		bonferroni_crit = bonf_crit,
		var_ref = 0.04,
		w2 = c(1, 1)
	))
	expect_equal(
		res_deg$adjusted_p_values[1L],
		pmin(1, 2 * 2 * stats::pnorm(-abs(0.6 / 0.2))),
		tolerance = 1e-12
	)
	expect_true(
		is.na(res_deg$adjusted_p_values[2L]) &&
			!is.nan(res_deg$adjusted_p_values[2L])
	)

	res_sub <- suppressMessages(fetwfe:::.simultaneous_cis_analytic_conservative(
		Sigma_1 = diag(c(0.04, 1e-20)),
		Sigma_2 = diag(c(0, 0)),
		estimates = c(0.6, 1e-9),
		K = 2L,
		pointwise_crit = pw_crit,
		bonferroni_crit = bonf_crit,
		var_ref = 0.04,
		w2 = c(1, 1)
	))
	expect_true(is.finite(fetwfe:::.compute_p_values(1e-9, 1e-10)))
	expect_equal(
		res_sub$adjusted_p_values[1L],
		pmin(1, 2 * 2 * stats::pnorm(-abs(0.6 / 0.2))),
		tolerance = 1e-12
	)
	expect_true(
		is.na(res_sub$adjusted_p_values[2L]) &&
			!is.nan(res_sub$adjusted_p_values[2L])
	)
})

test_that(".simultaneous_bootstrap_adjusted_p routes both paths through .compute_p_values", {
	bc_null <- list(
		ses = c(0.2, 0, 0),
		nondeg = c(TRUE, FALSE, TRUE),
		boot_max = NULL
	)
	est_null <- c(0.5, 0.1, 0)
	p_null <- fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_null, est_null)
	expect_equal(
		p_null[1L],
		2 * stats::pnorm(-abs(0.5 / 0.2)),
		tolerance = 1e-12
	)
	expect_true(is.na(p_null[2L]) && !is.nan(p_null[2L]))
	expect_true(is.na(p_null[3L]) && !is.nan(p_null[3L]))

	p_null_mock <- testthat::with_mocked_bindings(
		.compute_p_values = function(estimates, ses) {
			rep(0.73, length(estimates))
		},
		fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_null, est_null),
		.package = "fetwfe"
	)
	expect_equal(p_null_mock[1L], 0.73, tolerance = 1e-12)
	expect_true(is.na(p_null_mock[2L]))
	expect_equal(p_null_mock[3L], 0.73, tolerance = 1e-12)

	# Raw MC p-values are 0.2 (for |t| = 2.5) and 0 (for |t| = 4.0); sentinel 0.73
	# exceeds both so pmax() surfaces the mocked .compute_p_values() value.
	bc_boot <- list(
		ses = c(0.2, 0.2, 0),
		nondeg = c(TRUE, TRUE, FALSE),
		boot_max = c(1.0, 1.5, 2.0, 2.2, 3.0)
	)
	est_boot <- c(0.5, 0.8, 0)
	p_boot <- fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_boot, est_boot)
	expect_equal(
		p_boot[1:2],
		pmax(c(0.2, 0.0), 2 * stats::pnorm(-abs(c(0.5, 0.8) / 0.2))),
		tolerance = 1e-12
	)
	expect_true(is.na(p_boot[3L]) && !is.nan(p_boot[3L]))

	p_boot_mock <- testthat::with_mocked_bindings(
		.compute_p_values = function(estimates, ses) {
			rep(0.73, length(estimates))
		},
		fetwfe:::.simultaneous_bootstrap_adjusted_p(bc_boot, est_boot),
		.package = "fetwfe"
	)
	expect_equal(p_boot_mock[1:2], c(0.73, 0.73), tolerance = 1e-12)
	expect_true(is.na(p_boot_mock[3L]))

	expect_identical(
		fetwfe:::.simultaneous_bootstrap_adjusted_p(
			list(ses = numeric(0), nondeg = logical(0), boot_max = NULL),
			numeric(0)
		),
		numeric(0)
	)
	expect_identical(
		fetwfe:::.simultaneous_bootstrap_adjusted_p(
			list(ses = numeric(0), nondeg = logical(0), boot_max = c(1.0, 2.0)),
			numeric(0)
		),
		numeric(0)
	)
})

test_that(".att_wald_ci delegates to .wald_ci_bounds and preserves unnamed length-2 contract", {
	z95 <- stats::qnorm(0.975)
	ci <- fetwfe:::.att_wald_ci(c(estimate = 1.25), c(se = 0.2), alpha = 0.05)
	expect_null(names(ci))
	expect_length(ci, 2L)
	expect_equal(ci, c(1.25 - z95 * 0.2, 1.25 + z95 * 0.2), tolerance = 1e-12)

	ci_na <- fetwfe:::.att_wald_ci(1.25, NA_real_, alpha = 0.05)
	expect_true(all(is.na(ci_na)) && is.double(ci_na))

	ci_mock <- testthat::with_mocked_bindings(
		.wald_ci_bounds = function(estimates, ses, alpha) {
			list(ci_low = estimates - 100, ci_high = estimates + 100)
		},
		fetwfe:::.att_wald_ci(1.25, 0.2, alpha = 0.05),
		.package = "fetwfe"
	)
	expect_null(names(ci_mock))
	expect_equal(ci_mock, c(-98.75, 101.25), tolerance = 1e-12)
})

test_that("debiasedATT routes its analytic CI directly through .att_wald_ci", {
	fx <- .consolidate_fixture()
	z90 <- stats::qnorm(0.95)
	db <- fetwfe:::debiasedATT(fx$fit, alpha = 0.10)
	expect_equal(db$ci_low, db$att - z90 * db$se, tolerance = 1e-12)
	expect_equal(db$ci_high, db$att + z90 * db$se, tolerance = 1e-12)

	db_mock <- testthat::with_mocked_bindings(
		.att_wald_ci = function(estimate, se, alpha) {
			c(estimate - 250, estimate + 250)
		},
		fetwfe:::debiasedATT(fx$fit, alpha = 0.10),
		.package = "fetwfe"
	)
	expect_equal(db_mock$ci_low, db_mock$att - 250, tolerance = 1e-12)
	expect_equal(db_mock$ci_high, db_mock$att + 250, tolerance = 1e-12)
})

test_that("cohortTimeATTs, getCohortATTsFinal (via fetwfeWithSimulatedData), and eventStudy route through .wald_ci_bounds", {
	fx <- .consolidate_fixture()
	z95 <- stats::qnorm(0.975)

	# fetwfeWithSimulatedData(..., ci_type = "pointwise") -> getCohortATTsFinal()
	expect_false(isTRUE(fx$fit$catt_band_applied))
	expect_equal(
		fx$fit$catt_df$ci_low,
		fx$fit$catt_df$estimate - z95 * fx$fit$catt_df$se,
		tolerance = 1e-12
	)
	expect_equal(
		fx$fit$catt_df$ci_high,
		fx$fit$catt_df$estimate + z95 * fx$fit$catt_df$se,
		tolerance = 1e-12
	)
	fit_mock <- testthat::with_mocked_bindings(
		.wald_ci_bounds = function(estimates, ses, alpha) {
			list(ci_low = estimates - 100, ci_high = estimates + 100)
		},
		fetwfeWithSimulatedData(
			fx$sim,
			ci_type = "pointwise",
			lambda_selection = "bic"
		),
		.package = "fetwfe"
	)
	expect_equal(
		fit_mock$catt_df$ci_low,
		fit_mock$catt_df$estimate - 100,
		tolerance = 1e-12
	)
	expect_equal(
		fit_mock$catt_df$ci_high,
		fit_mock$catt_df$estimate + 100,
		tolerance = 1e-12
	)

	# cohortTimeATTs()
	cta <- cohortTimeATTs(fx$fit, alpha = 0.05)
	expect_equal(cta$ci_low, cta$estimate - z95 * cta$se, tolerance = 1e-12)
	expect_equal(cta$ci_high, cta$estimate + z95 * cta$se, tolerance = 1e-12)
	cta_mock <- testthat::with_mocked_bindings(
		.wald_ci_bounds = function(estimates, ses, alpha) {
			list(ci_low = estimates - 100, ci_high = estimates + 100)
		},
		cohortTimeATTs(fx$fit, alpha = 0.05),
		.package = "fetwfe"
	)
	expect_equal(cta_mock$ci_low, cta_mock$estimate - 100, tolerance = 1e-12)
	expect_equal(cta_mock$ci_high, cta_mock$estimate + 100, tolerance = 1e-12)

	# eventStudy(..., ci_type = "pointwise")
	es <- eventStudy(fx$fit, alpha = 0.05, ci_type = "pointwise")
	expect_equal(es$ci_low, es$estimate - z95 * es$se, tolerance = 1e-12)
	expect_equal(es$ci_high, es$estimate + z95 * es$se, tolerance = 1e-12)
	es_mock <- testthat::with_mocked_bindings(
		.wald_ci_bounds = function(estimates, ses, alpha) {
			list(ci_low = estimates - 100, ci_high = estimates + 100)
		},
		eventStudy(fx$fit, alpha = 0.05, ci_type = "pointwise"),
		.package = "fetwfe"
	)
	expect_equal(es_mock$ci_low, es_mock$estimate - 100, tolerance = 1e-12)
	expect_equal(es_mock$ci_high, es_mock$estimate + 100, tolerance = 1e-12)
})

test_that("plot(fit, type = 'catt', alpha = 0.1) routes through .wald_ci_bounds", {
	skip_if_not_installed("ggplot2")
	fx <- .consolidate_fixture()
	z90 <- stats::qnorm(0.95)

	p <- plot(fx$fit, type = "catt", alpha = 0.1)
	expect_equal(
		p$data$ci_low,
		p$data$estimate - z90 * p$data$se,
		tolerance = 1e-12
	)
	expect_equal(
		p$data$ci_high,
		p$data$estimate + z90 * p$data$se,
		tolerance = 1e-12
	)

	p_mock <- testthat::with_mocked_bindings(
		.wald_ci_bounds = function(estimates, ses, alpha) {
			list(ci_low = estimates - 100, ci_high = estimates + 100)
		},
		plot(fx$fit, type = "catt", alpha = 0.1),
		.package = "fetwfe"
	)
	expect_equal(
		p_mock$data$ci_low,
		p_mock$data$estimate - 100,
		tolerance = 1e-12
	)
	expect_equal(
		p_mock$data$ci_high,
		p_mock$data$estimate + 100,
		tolerance = 1e-12
	)
})

test_that(".fit_q1_nuisance routes seed clipping through .clip_seed_to_int_max and stays deterministic", {
	set.seed(4441)
	N <- 20L
	T_ <- 4L
	n <- N * T_
	p <- 12L
	X <- matrix(stats::rnorm(n * p), n, p)
	y <- X[, 1] * 0.8 + stats::rnorm(n)

	set.seed(111L)
	state0 <- .Random.seed
	th1 <- fetwfe:::.fit_q1_nuisance(X, y, N = N, T = T_, cv_folds = 5L)
	expect_identical(.Random.seed, state0)

	set.seed(999L)
	th2 <- fetwfe:::.fit_q1_nuisance(X, y, N = N, T = T_, cv_folds = 5L)
	expect_equal(th1, th2, tolerance = 1e-12)

	orig_cv <- fetwfe:::.cv_grpreg_label_free
	cap_x <- NULL
	cap_seed <- NULL
	testthat::with_mocked_bindings(
		.clip_seed_to_int_max = function(x) {
			cap_x <<- x
			77777L
		},
		.cv_grpreg_label_free = function(
			X,
			y,
			N,
			T,
			gamma,
			cv_folds,
			cv_seed,
			...
		) {
			cap_seed <<- cv_seed
			orig_cv(X, y, N, T, gamma, cv_folds, cv_seed, ...)
		},
		fetwfe:::.fit_q1_nuisance(X, y, N = N, T = T_, cv_folds = 5L),
		.package = "fetwfe"
	)
	expect_identical(cap_x, as.numeric(N) * as.numeric(T_))
	expect_identical(cap_seed, 77777L)
})

test_that(".cv_lambda_node routes seed clipping through .clip_seed_to_int_max and stays deterministic", {
	set.seed(4442)
	N_units <- 12L
	T_ <- 5L
	n <- N_units * T_
	p <- 40L
	X <- matrix(stats::rnorm(n * p), n, p)
	Sig <- crossprod(X) / n
	a <- c(stats::rnorm(4), rep(0, p - 4)) * 0.3

	set.seed(111L)
	state0 <- .Random.seed
	r1 <- fetwfe:::.cv_lambda_node(
		Sig,
		a,
		X,
		N_units = N_units,
		T = T_,
		nfolds = 5L
	)
	expect_identical(.Random.seed, state0)

	set.seed(999L)
	r2 <- fetwfe:::.cv_lambda_node(
		Sig,
		a,
		X,
		N_units = N_units,
		T = T_,
		nfolds = 5L
	)
	expect_identical(r1$lambda_c, r2$lambda_c)
	expect_equal(r1$cv_loss, r2$cv_loss, tolerance = 1e-12)

	orig_wpr <- fetwfe:::.with_preserved_rng
	cap_x <- NULL
	cap_seed <- NULL
	testthat::with_mocked_bindings(
		.clip_seed_to_int_max = function(x) {
			cap_x <<- x
			88888L
		},
		.with_preserved_rng = function(seed, expr) {
			cap_seed <<- seed
			orig_wpr(seed, expr)
		},
		fetwfe:::.cv_lambda_node(
			Sig,
			a,
			X,
			N_units = N_units,
			T = T_,
			nfolds = 5L
		),
		.package = "fetwfe"
	)
	expect_identical(cap_x, as.numeric(N_units) * as.numeric(T_))
	expect_identical(cap_seed, 88888L)
})
