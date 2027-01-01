# Regression tests for #668: simultaneousCIs() all-zero-support bootstrap
# return schema and analytic Gaussian correlation symmetrization/clamping.

.CORE_SC_NAMES_668 <- c(
	"ci",
	"adjusted_p_values",
	"critical_value",
	"pointwise_critical_value",
	"bonferroni_critical_value",
	"family",
	"alpha",
	"K"
)

.BOOT_SC_NAMES_668 <- c(
	.CORE_SC_NAMES_668,
	"method",
	"B",
	"seed",
	"multiplier",
	"regime"
)

test_that("fixed-p all-zero-support bootstrap returns full bootstrap schema (#668)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 0,
		seed = 11
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 11
	)
	fit <- fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)

	expect_lt(fit$p, fit$N * fit$T)
	expect_true(all(fit$beta_hat[fit$treat_inds] == 0))
	expect_true(isTRUE(fit$internal$calc_ses))

	sc <- suppressMessages(simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 50,
		seed = 7L,
		multiplier = "webb"
	))
	expect_s3_class(sc, "simultaneous_cis")
	expect_identical(names(sc), .BOOT_SC_NAMES_668)
	expect_identical(sc$method, "bootstrap")
	expect_identical(sc$B, 50L)
	expect_identical(sc$seed, 7L)
	expect_identical(sc$multiplier, "webb")
	expect_identical(sc$regime, "fixed-p")

	sc_es <- suppressMessages(simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 50,
		seed = 7L,
		multiplier = "webb"
	))
	expect_s3_class(sc_es, "simultaneous_cis")
	expect_identical(names(sc_es), .BOOT_SC_NAMES_668)
	expect_identical(sc_es$method, "bootstrap")
	expect_identical(sc_es$B, 50L)
	expect_identical(sc_es$seed, 7L)
	expect_identical(sc_es$multiplier, "webb")
	expect_identical(sc_es$regime, "fixed-p")

	td <- generics::tidy(sc)
	expect_s3_class(td, "data.frame")
	expect_identical(nrow(td), 3L)
	expect_true(all(td$estimate == 0))

	sc_null <- suppressMessages(simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 50,
		seed = NULL,
		multiplier = "rademacher"
	))
	expect_identical(names(sc_null), .BOOT_SC_NAMES_668)
	expect_true("seed" %in% names(sc_null))
	expect_null(sc_null$seed)

	expect_no_warning(out <- capture.output(print(sc)))
	expect_false(any(grepl(
		"High-dimensional (p >= NT) desparsified band",
		out,
		fixed = TRUE
	)))

	sc_an <- suppressMessages(simultaneousCIs(
		fit,
		family = "cohort",
		method = "analytic"
	))
	expect_identical(names(sc_an), .CORE_SC_NAMES_668)

	# Direct internal call normalizes partial multiplier strings.
	sc_int <- suppressMessages(fetwfe:::.simultaneous_cis_impl(
		x = fit,
		family = "cohort",
		alpha = NULL,
		contrasts = NULL,
		has_valid_ses = TRUE,
		method = "bootstrap",
		B = 25,
		seed = 3L,
		multiplier = "mam"
	))
	expect_identical(names(sc_int), .BOOT_SC_NAMES_668)
	expect_identical(sc_int$method, "bootstrap")
	expect_identical(sc_int$B, 25L)
	expect_identical(sc_int$seed, 3L)
	expect_identical(sc_int$multiplier, "mammen")
	expect_identical(sc_int$regime, "fixed-p")
})

test_that("high-dim all-zero-support betwfe bootstrap returns full bootstrap schema (#668)", {
	coefs <- genCoefs(
		G = 4,
		T = 6,
		d = 12,
		density = 0.5,
		eff_size = 2,
		seed = 55
	)
	sim <- simulateData(
		coefs,
		N = 30,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 55
	)
	fit <- betwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)

	expect_gte(fit$p, fit$N * fit$T)
	expect_true(all(fit$beta_hat[fit$treat_inds] == 0))
	expect_true(isTRUE(fit$internal$calc_ses))

	expect_warning(
		sc <- simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 40L,
			seed = 11L,
			multiplier = "mammen"
		),
		"bridge selection is NOT ",
		fixed = TRUE
	)
	expect_s3_class(sc, "simultaneous_cis")
	expect_identical(names(sc), .BOOT_SC_NAMES_668)
	expect_identical(sc$method, "bootstrap")
	expect_identical(sc$B, 40L)
	expect_identical(sc$seed, 11L)
	expect_identical(sc$multiplier, "mammen")
	expect_identical(sc$regime, "fixed-p")

	expect_no_warning(out <- capture.output(print(sc)))
	expect_false(any(grepl(
		"High-dimensional (p >= NT) desparsified band",
		out,
		fixed = TRUE
	)))
})

test_that(".simultaneous_cis_analytic_gaussian() clamps correlation overshoot in (1, 1 + 1e-8] (#668)", {
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)
	estimates_2 <- c(1.5, -0.75)

	for (sgn in c(1, -1)) {
		for (eps in c(1e-10, 1e-9, 1e-8)) {
			Sigma_1 <- matrix(
				c(1, sgn * (1 + eps), sgn * (1 + eps), 1),
				2L,
				2L
			)
			expect_no_warning(
				res <- fetwfe:::.simultaneous_cis_analytic_gaussian(
					Sigma_1 = Sigma_1,
					Sigma_2 = matrix(0, 2L, 2L),
					estimates = estimates_2,
					K = 2L,
					alpha = alpha,
					pointwise_crit = pointwise_crit,
					var_ref = 1e-4,
					w2 = c(1, 1)
				)
			)
			expect_equal(res$crit, pointwise_crit, tolerance = 1e-3)
			expect_equal(
				res$adjusted_p_values,
				2 * stats::pnorm(-abs(estimates_2 / res$ses)),
				tolerance = 1e-3
			)
		}
	}

	Sigma_3x3 <- matrix(1 + 1e-9, 3L, 3L)
	diag(Sigma_3x3) <- 1
	estimates_3 <- c(1.5, -0.75, 0.5)
	expect_no_warning(
		res3 <- fetwfe:::.simultaneous_cis_analytic_gaussian(
			Sigma_1 = Sigma_3x3,
			Sigma_2 = matrix(0, 3L, 3L),
			estimates = estimates_3,
			K = 3L,
			alpha = alpha,
			pointwise_crit = pointwise_crit,
			var_ref = 1e-4,
			w2 = rep(1, 3L)
		)
	)
	expect_equal(res3$crit, pointwise_crit, tolerance = 1e-3)
	expect_equal(
		res3$adjusted_p_values,
		2 * stats::pnorm(-abs(estimates_3 / res3$ses)),
		tolerance = 1e-3
	)
})

test_that(".simultaneous_cis_analytic_gaussian() symmetrizes before and after cov2cor() and preserves matrix attributes (#668)", {
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)
	real_qmv <- fetwfe:::.mvtnorm_qmvnorm_with_retry

	# Asymmetric Sigma_nd straddling 1 + 1e-8 whose symmetric average is <= 1 + 1e-8.
	Sigma_asym <- matrix(
		c(1, 1 + 1.5e-8, 1 + 0.5e-8, 1),
		2L,
		2L,
		dimnames = list(c("a", "b"), c("a", "b"))
	)
	captured_asym <- NULL
	testthat::with_mocked_bindings(
		.mvtnorm_qmvnorm_with_retry = function(alpha, corr, maxpts, abseps) {
			captured_asym <<- corr
			real_qmv(alpha, corr, maxpts, abseps)
		},
		.package = "fetwfe",
		{
			res_asym <- fetwfe:::.simultaneous_cis_analytic_gaussian(
				Sigma_1 = Sigma_asym,
				Sigma_2 = matrix(0, 2L, 2L),
				estimates = c(1.0, -0.5),
				K = 2L,
				alpha = alpha,
				pointwise_crit = pointwise_crit,
				var_ref = 1e-4,
				w2 = c(1, 1)
			)
			expect_equal(res_asym$crit, pointwise_crit, tolerance = 1e-3)
		}
	)
	expect_true(is.matrix(captured_asym))
	expect_identical(dim(captured_asym), c(2L, 2L))
	expect_identical(dimnames(captured_asym), list(c("a", "b"), c("a", "b")))
	expect_true(isSymmetric(captured_asym, tol = 0))
	expect_identical(unname(diag(captured_asym)), c(1, 1))
	expect_true(all(abs(captured_asym) <= 1))

	# Exact symmetric non-unit-diagonal matrix with floating-point cov2cor() asymmetry.
	Sigma_ulp <- matrix(c(1.473231, 3.068963, 3.068963, 9.890028), 2L, 2L)
	expect_true(isSymmetric(Sigma_ulp, tol = 0))
	expect_false(isSymmetric(stats::cov2cor(Sigma_ulp), tol = 0))

	captured_ulp <- NULL
	testthat::with_mocked_bindings(
		.mvtnorm_qmvnorm_with_retry = function(alpha, corr, maxpts, abseps) {
			captured_ulp <<- corr
			real_qmv(alpha, corr, maxpts, abseps)
		},
		.package = "fetwfe",
		{
			fetwfe:::.simultaneous_cis_analytic_gaussian(
				Sigma_1 = Sigma_ulp,
				Sigma_2 = matrix(0, 2L, 2L),
				estimates = c(1.0, -0.5),
				K = 2L,
				alpha = alpha,
				pointwise_crit = pointwise_crit,
				var_ref = 1e-4,
				w2 = c(1, 1)
			)
		}
	)
	expect_true(is.matrix(captured_ulp))
	expect_identical(dim(captured_ulp), c(2L, 2L))
	expect_true(isSymmetric(captured_ulp, tol = 0))
	expect_identical(unname(diag(captured_ulp)), c(1, 1))
	expect_true(all(abs(captured_ulp) <= 1))
})

test_that(".simultaneous_cis_analytic_gaussian() rejects > 1 + 1e-8, non-finite, and indefinite matrices (#668)", {
	alpha <- 0.05
	pointwise_crit <- stats::qnorm(1 - alpha / 2)

	for (sgn in c(1, -1)) {
		Sigma_bad <- matrix(
			c(1, sgn * (1 + 1e-7), sgn * (1 + 1e-7), 1),
			2L,
			2L
		)
		expect_error(
			fetwfe:::.simultaneous_cis_analytic_gaussian(
				Sigma_1 = Sigma_bad,
				Sigma_2 = matrix(0, 2L, 2L),
				estimates = c(1, 1),
				K = 2L,
				alpha = alpha,
				pointwise_crit = pointwise_crit,
				var_ref = 1e-4,
				w2 = c(1, 1)
			),
			"invalid correlation matrix",
			fixed = TRUE
		)
	}

	for (bad_val in c(NaN, Inf)) {
		Sigma_nf <- matrix(c(1, bad_val, bad_val, 1), 2L, 2L)
		expect_error(
			fetwfe:::.simultaneous_cis_analytic_gaussian(
				Sigma_1 = Sigma_nf,
				Sigma_2 = matrix(0, 2L, 2L),
				estimates = c(1, 1),
				K = 2L,
				alpha = alpha,
				pointwise_crit = pointwise_crit,
				var_ref = 1e-4,
				w2 = c(1, 1)
			),
			"invalid correlation matrix",
			fixed = TRUE
		)
	}

	Sigma_indef <- matrix(
		c(1, 0.9, 0.9, 0.9, 1, -0.9, 0.9, -0.9, 1),
		3L,
		3L
	)
	expect_lt(
		min(eigen(Sigma_indef, symmetric = TRUE, only.values = TRUE)$values),
		0
	)
	expect_error(
		fetwfe:::.simultaneous_cis_analytic_gaussian(
			Sigma_1 = Sigma_indef,
			Sigma_2 = matrix(0, 3L, 3L),
			estimates = c(1, 1, 1),
			K = 3L,
			alpha = alpha,
			pointwise_crit = pointwise_crit,
			var_ref = 1e-4,
			w2 = rep(1, 3L)
		),
		"positive semidefinite",
		fixed = TRUE
	)
})

test_that(".fit_band_for_family() does not degrade to NULL on correlation rounding overshoot (#668)", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 17
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 17
	)
	fit <- fetwfeWithSimulatedData(sim, q = 0.5, verbose = FALSE)

	expect_identical(as.integer(fit$G), 2L)
	expect_true(any(fit$beta_hat[fit$treat_inds] != 0))

	band <- testthat::with_mocked_bindings(
		.assemble_joint_cov_var1 = function(...) {
			matrix(c(1, 1 + 1e-9, 1 + 1e-9, 1), 2L, 2L)
		},
		.assemble_joint_cov_var2 = function(...) {
			matrix(0, 2L, 2L)
		},
		.package = "fetwfe",
		fetwfe:::.fit_band_for_family(fit, "cohort", 0.05, 2L)
	)
	expect_false(is.null(band))
	expect_identical(length(band$ci_low), 2L)
	expect_identical(length(band$ci_high), 2L)
	expect_identical(length(band$adjusted_p_values), 2L)
	expect_true(all(is.finite(band$ci_low)))
	expect_true(all(is.finite(band$ci_high)))
	expect_true(all(band$ci_high > band$ci_low))
	expect_true(all(is.finite(band$adjusted_p_values)))
})
