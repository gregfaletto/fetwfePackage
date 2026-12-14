# Tests for #396: (1) every CI accessor rejects an invalid `alpha` via the shared
# .validate_alpha_arg() guard -- eventStudy()/plot() formerly accepted it and
# silently returned inverted intervals; (2) plot(type = "catt") orders cohorts
# numerically, not alphabetically; (3) simultaneousCIs() validates its nodewise
# (riesz) controls like debiasedATT() does.

# Alpha-validation and CATT-ordering regression suite (#495).
skip_on_cran()

.fit_396 <- local({
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 1)
	sim <- simulateData(
		cf,
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fetwfeWithSimulatedData(sim)
})

test_that("every CI accessor rejects an invalid alpha with the shared (0, 1) message (#396)", {
	msg <- "must be a single number in \\(0, 1\\)"
	# eventStudy().
	expect_error(eventStudy(.fit_396, alpha = 1.5), msg)
	expect_error(eventStudy(.fit_396, alpha = NA_real_), msg)
	# The three consolidated sites keep rejecting it (now via the shared helper).
	expect_error(cohortTimeATTs(.fit_396, alpha = 1.5), msg)
	expect_error(debiasedATT(.fit_396, alpha = 1.5), msg)
	expect_error(simultaneousCIs(.fit_396, alpha = 1.5), msg)
	# Boundary / type violations all rejected.
	expect_error(eventStudy(.fit_396, alpha = 0), msg)
	expect_error(eventStudy(.fit_396, alpha = 1), msg)
	expect_error(eventStudy(.fit_396, alpha = c(0.05, 0.1)), msg)
	# Valid alpha (default and explicit) is unaffected: the guards are no-ops.
	expect_s3_class(eventStudy(.fit_396), "eventStudy")
	expect_s3_class(eventStudy(.fit_396, alpha = 0.1), "eventStudy")
	expect_s3_class(cohortTimeATTs(.fit_396, alpha = 0.1), "cohortTimeATTs")
	# plot(), both views.
	skip_if_not_installed("ggplot2")
	expect_error(plot(.fit_396, type = "catt", alpha = 1.5), msg)
	expect_error(plot(.fit_396, type = "event_study", alpha = 1.5), msg)
})

test_that("plot(type = 'catt') orders the cohort axis numerically, not alphabetically (#396)", {
	skip_if_not_installed("ggplot2")
	# >= 10 cohorts so the string order ("10" before "2") diverges from numeric.
	cf <- genCoefs(G = 10, T = 12, d = 1, density = 0.5, eff_size = 2, seed = 2)
	sim <- simulateData(
		cf,
		N = 600,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 2
	)
	fit <- fetwfeWithSimulatedData(sim)
	p <- plot(fit, type = "catt")
	xl <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()
	# Numeric order: "10"/"11" come AFTER "9", not after "1".
	expect_identical(xl, as.character(sort(as.numeric(xl))))
	expect_gt(match("10", xl), match("9", xl))
})

test_that("simultaneousCIs() and debiasedATT() validate their nodewise controls (#396, #614, #612)", {
	doors <- list(
		list(
			fn = simultaneousCIs,
			name = "simultaneousCIs",
			cls = "simultaneous_cis"
		),
		list(
			fn = debiasedATT,
			name = "debiasedATT",
			cls = "debiased_att"
		)
	)
	for (door in doors) {
		for (bad in list(Inf, -Inf, NaN, NA_real_, 0, -1, "bad", c(1, 2))) {
			expect_error(
				door$fn(.fit_396, lambda_c = bad),
				sprintf(
					"%s(): `lambda_c` must be a single finite positive number or \"cv\".",
					door$name
				),
				fixed = TRUE
			)
		}
		for (bad in list(
			0,
			-1,
			1.5,
			2147483647.5,
			-Inf,
			NA_real_,
			NaN,
			c(1L, 2L),
			"5000"
		)) {
			expect_error(
				door$fn(.fit_396, riesz_max_iter = bad),
				sprintf(
					"%s(): `riesz_max_iter` must be a single positive integer.",
					door$name
				),
				fixed = TRUE
			)
		}
		for (bad in list(Inf, 3e9, 2147483648)) {
			expect_error(
				door$fn(.fit_396, riesz_max_iter = bad),
				sprintf(
					"%s(): `riesz_max_iter` must be within +/- .Machine$integer.max (2147483647);",
					door$name
				),
				fixed = TRUE
			)
		}
		for (bad in list(0, -1, NA_real_, NaN, Inf, -Inf, c(1e-9, 1e-8))) {
			expect_error(
				door$fn(.fit_396, riesz_tol = bad),
				sprintf(
					"%s(): `riesz_tol` must be a single finite positive number.",
					door$name
				),
				fixed = TRUE
			)
		}
		for (bad in list(0, -1, NA_real_, NaN, -Inf, "10", c(1, 2))) {
			expect_error(
				door$fn(.fit_396, cv_time_budget = bad),
				sprintf(
					"%s(): `cv_time_budget` must be a single positive number (seconds) or `Inf`.",
					door$name
				),
				fixed = TRUE
			)
		}
		# Unified validation order: riesz_tol is checked before cv_time_budget.
		expect_error(
			door$fn(.fit_396, riesz_tol = 0, cv_time_budget = 0),
			sprintf(
				"%s(): `riesz_tol` must be a single finite positive number.",
				door$name
			),
			fixed = TRUE
		)
		# Valid controls, including whole-number doubles, "cv", and Inf budget.
		expect_s3_class(
			door$fn(
				.fit_396,
				lambda_c = "cv",
				riesz_max_iter = 5000,
				riesz_tol = 1e-9,
				cv_time_budget = Inf
			),
			door$cls
		)
		expect_s3_class(
			door$fn(
				.fit_396,
				lambda_c = 1.5,
				riesz_max_iter = 5000L,
				riesz_tol = 1e-6,
				cv_time_budget = 10
			),
			door$cls
		)
	}
})

test_that(".validate_highdim_nodewise_args() returns integer storage across [1, .Machine$integer.max] (#614, #612)", {
	expect_identical(
		fetwfe:::.validate_highdim_nodewise_args(1.0, 1, 1e-9, Inf, "fn"),
		1L
	)
	expect_identical(
		fetwfe:::.validate_highdim_nodewise_args("cv", 5000, 1e-9, Inf, "fn"),
		5000L
	)
	expect_identical(
		fetwfe:::.validate_highdim_nodewise_args("cv", 5000L, 1e-9, 30, "fn"),
		5000L
	)
	expect_identical(
		fetwfe:::.validate_highdim_nodewise_args(
			1.0,
			as.double(.Machine$integer.max),
			1e-9,
			Inf,
			"fn"
		),
		2147483647L
	)
	expect_error(
		fetwfe:::.validate_highdim_nodewise_args(
			1.0,
			.Machine$integer.max + 0.5,
			1e-9,
			Inf,
			"fn"
		),
		"fn(): `riesz_max_iter` must be a single positive integer.",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_highdim_nodewise_args(
			1.0,
			.Machine$integer.max + 1,
			1e-9,
			Inf,
			"fn"
		),
		"fn(): `riesz_max_iter` must be within +/- .Machine$integer.max (2147483647); got 2147483648.",
		fixed = TRUE
	)
})

test_that("simultaneousCIs() and debiasedATT() delegate nodewise validation to .validate_highdim_nodewise_args() (#614)", {
	real_fn <- fetwfe:::.validate_highdim_nodewise_args
	seen <- list()
	testthat::with_mocked_bindings(
		.validate_highdim_nodewise_args = function(
			lambda_c,
			riesz_max_iter,
			riesz_tol,
			cv_time_budget,
			fn_name
		) {
			seen[[length(seen) + 1L]] <<- list(
				lambda_c = lambda_c,
				riesz_max_iter = riesz_max_iter,
				riesz_tol = riesz_tol,
				cv_time_budget = cv_time_budget,
				fn_name = fn_name
			)
			real_fn(
				lambda_c = lambda_c,
				riesz_max_iter = riesz_max_iter,
				riesz_tol = riesz_tol,
				cv_time_budget = cv_time_budget,
				fn_name = fn_name
			)
		},
		{
			expect_s3_class(
				simultaneousCIs(
					.fit_396,
					lambda_c = 2.5,
					riesz_max_iter = 123,
					riesz_tol = 1e-7,
					cv_time_budget = 42
				),
				"simultaneous_cis"
			)
			expect_s3_class(
				debiasedATT(
					.fit_396,
					lambda_c = 2.5,
					riesz_max_iter = 123,
					riesz_tol = 1e-7,
					cv_time_budget = 42
				),
				"debiased_att"
			)
		},
		.package = "fetwfe"
	)
	expect_identical(length(seen), 2L)
	expect_identical(
		seen[[1L]],
		list(
			lambda_c = 2.5,
			riesz_max_iter = 123,
			riesz_tol = 1e-7,
			cv_time_budget = 42,
			fn_name = "simultaneousCIs"
		)
	)
	expect_identical(
		seen[[2L]],
		list(
			lambda_c = 2.5,
			riesz_max_iter = 123,
			riesz_tol = 1e-7,
			cv_time_budget = 42,
			fn_name = "debiasedATT"
		)
	)
})

test_that("simultaneousCIs() passes coerced integer riesz_max_iter to .simultaneous_cis_bootstrap() (#614)", {
	real_boot <- fetwfe:::.simultaneous_cis_bootstrap
	received_max_iter <- NULL
	testthat::with_mocked_bindings(
		.simultaneous_cis_bootstrap = function(..., riesz_max_iter) {
			received_max_iter <<- riesz_max_iter
			real_boot(..., riesz_max_iter = riesz_max_iter)
		},
		{
			res <- simultaneousCIs(
				.fit_396,
				method = "bootstrap",
				B = 5L,
				seed = 1L,
				riesz_max_iter = 123
			)
			expect_s3_class(res, "simultaneous_cis")
		},
		.package = "fetwfe"
	)
	expect_identical(received_max_iter, 123L)
})
