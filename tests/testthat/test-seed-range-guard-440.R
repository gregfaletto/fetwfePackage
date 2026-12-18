library(testthat)
library(fetwfe)

# Out-of-range seed/B guards (+/- .Machine$integer.max) and *WithSimulatedData()
# partial-matching contracts. Match "integer.max" (fixed = TRUE) to distinguish
# the package error from base R's set.seed(), and wrap no-warning checks in try().

coefs <- genCoefs(G = 3, T = 4, d = 2, density = 0.5, eff_size = 1, seed = 1)
sim <- simulateData(
	coefs,
	N = 40,
	sig_eps_sq = 0.5,
	sig_eps_c_sq = 0.5,
	seed = 2
)
fit <- suppressWarnings(suppressMessages(fetwfeWithSimulatedData(sim)))

test_that("Group A: .apply_seed() rejects out-of-range seeds", {
	expect_error(fetwfe:::.apply_seed(3e9), "integer.max", fixed = TRUE)
	expect_error(fetwfe:::.apply_seed(-3e9), "integer.max", fixed = TRUE)
	# R's integer minimum is -2147483647, so -2147483648 overflows too.
	expect_error(
		fetwfe:::.apply_seed(-2147483648),
		"integer.max",
		fixed = TRUE
	)
	expect_error(fetwfe:::.apply_seed(Inf), "integer.max", fixed = TRUE)
	expect_error(fetwfe:::.apply_seed(-Inf), "integer.max", fixed = TRUE)
})

test_that("Group A: the base-R coercion warning no longer fires", {
	expect_no_warning(try(fetwfe:::.apply_seed(3e9), silent = TRUE))
})

test_that("Group A: the non-integral sliver above the ceiling is rejected", {
	# Magnitude check fires before truncation; digits = 15 keeps .9 unrounded.
	expect_error(
		fetwfe:::.apply_seed(2147483647.9),
		"got 2147483647.9",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.apply_seed(-2147483647.9),
		"got -2147483647.9",
		fixed = TRUE
	)
})

test_that("Group A: an absurd magnitude does not produce an absurd message", {
	# 1e15 band guard in .format_int_max_range() keeps huge values readable.
	msg <- tryCatch(fetwfe:::.apply_seed(1e300), error = conditionMessage)
	expect_match(msg, "integer.max", fixed = TRUE)
	expect_match(msg, "got 1e+300", fixed = TRUE)
	expect_lt(nchar(msg), 250)
})

test_that("Group A: the shared predicate is NA-safe by contract", {
	# .exceeds_integer_max() must return TRUE (not NA) on NA/NaN/Inf.
	expect_true(fetwfe:::.exceeds_integer_max(NA))
	expect_true(fetwfe:::.exceeds_integer_max(NA_real_))
	expect_true(fetwfe:::.exceeds_integer_max(NA_integer_))
	expect_true(fetwfe:::.exceeds_integer_max(NaN))
	expect_true(fetwfe:::.exceeds_integer_max(Inf))
	expect_false(fetwfe:::.exceeds_integer_max(.Machine$integer.max))
})

test_that("Group B: exactly .Machine$integer.max is still accepted", {
	# Strict '>' boundary: clipped default seeds equal .Machine$integer.max.
	expect_no_error(fetwfe:::.apply_seed(.Machine$integer.max))
	expect_no_warning(fetwfe:::.apply_seed(.Machine$integer.max))
	expect_no_error(fetwfe:::.apply_seed(-.Machine$integer.max))
	expect_no_warning(fetwfe:::.apply_seed(-.Machine$integer.max))
})

test_that("Group B: the boundary seed is actually applied, not skipped", {
	# Compare draws (not a pass-through value) to confirm set.seed() ran.
	got <- fetwfe:::.with_preserved_rng(.Machine$integer.max, runif(1))
	set.seed(.Machine$integer.max)
	expect_identical(got, runif(1))
})

test_that("Group C: NULL / NA / NaN seeds still mean 'ambient RNG'", {
	# Early return for NULL/NA must run before .exceeds_integer_max().
	expect_no_error(fetwfe:::.apply_seed(NULL))
	expect_no_error(fetwfe:::.apply_seed(NA))
	expect_no_error(fetwfe:::.apply_seed(NA_real_))
	expect_no_error(fetwfe:::.apply_seed(NA_integer_))
	# is.na(NaN) is TRUE, so NaN routes through the ambient-RNG early return.
	expect_no_error(fetwfe:::.apply_seed(NaN))
})

test_that("Group C: an in-range seed still reaches set.seed()", {
	fetwfe:::.apply_seed(1)
	got <- runif(1)
	set.seed(1)
	expect_identical(got, runif(1))
})

test_that("Group D: .validate_boot_args() range-checks `seed`", {
	expect_error(
		fetwfe:::.validate_boot_args(100, 3e9, "simultaneousCIs"),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_boot_args(100, 3e9, "simultaneousCIs"),
		"simultaneousCIs()",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_boot_args(100, -3e9, "simultaneousCIs"),
		"integer.max",
		fixed = TRUE
	)
	# Inf != round(Inf) is FALSE, so !is.finite() must catch Inf.
	expect_error(
		fetwfe:::.validate_boot_args(100, Inf, "simultaneousCIs"),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_boot_args(100, 3e9, "debiasedATT"),
		"debiasedATT()",
		fixed = TRUE
	)
})

test_that("Group D: .validate_boot_args() range-checks `B`", {
	expect_error(
		fetwfe:::.validate_boot_args(3e9, NULL, "simultaneousCIs"),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_boot_args(3e9, NULL, "simultaneousCIs"),
		"simultaneousCIs()",
		fixed = TRUE
	)
	expect_error(
		fetwfe:::.validate_boot_args(Inf, NULL, "simultaneousCIs"),
		"integer.max",
		fixed = TRUE
	)
	expect_no_warning(
		try(
			fetwfe:::.validate_boot_args(3e9, NULL, "simultaneousCIs"),
			silent = TRUE
		)
	)
})

test_that("Group D: unchanged-behavior anchors", {
	expect_identical(
		fetwfe:::.validate_boot_args(100, .Machine$integer.max, "x"),
		100L
	)
	expect_no_warning(
		fetwfe:::.validate_boot_args(100, .Machine$integer.max, "x")
	)
	expect_identical(fetwfe:::.validate_boot_args(100, NULL, "x"), 100L)
	# .validate_boot_args() rejects non-integral 1.5; .apply_seed() truncates it.
	expect_error(
		fetwfe:::.validate_boot_args(100, 1.5, "x"),
		"must be NULL or a single integer",
		fixed = TRUE
	)
	expect_no_error(fetwfe:::.apply_seed(1.5))
	expect_error(
		fetwfe:::.validate_boot_args(0, NULL, "x"),
		"must be a single positive integer",
		fixed = TRUE
	)
})

test_that("Group E: fetwfe() rejects an out-of-range cv_seed at entry", {
	df <- generate_panel_data()
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_seed = 3e9
		),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_seed = 3e9
		),
		"Invalid inputs:",
		fixed = TRUE
	)
})

test_that("Group E: betwfe() rejects an out-of-range cv_seed at entry", {
	df <- generate_panel_data()
	expect_error(
		betwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_seed = 3e9
		),
		"integer.max",
		fixed = TRUE
	)
})

test_that("Group E: the cv_seed violation joins the collect-all list", {
	df <- generate_panel_data()
	msg <- tryCatch(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_seed = 3e9,
			cv_folds = 1L
		),
		error = conditionMessage
	)
	expect_match(msg, "integer.max", fixed = TRUE)
	expect_match(msg, "cv_folds must be an integer >= 2", fixed = TRUE)
})

test_that("Group E: the *WithSimulatedData() wrappers forward cv_seed", {
	expect_error(
		fetwfeWithSimulatedData(sim, cv_seed = 3e9),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		betwfeWithSimulatedData(sim, cv_seed = 3e9),
		"integer.max",
		fixed = TRUE
	)
})

test_that("Group E: cv_seed = .Machine$integer.max is not rejected", {
	df <- generate_panel_data()
	expect_no_error(
		fetwfe:::checkFetwfeInputs(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = c("cov1", "cov2"),
			cv_seed = .Machine$integer.max
		)
	)
})

test_that("Group F: simulateData() and simulateDataCore() reject 3e9", {
	expect_error(
		simulateData(
			coefs,
			N = 40,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			seed = 3e9
		),
		"integer.max",
		fixed = TRUE
	)
	expect_no_warning(
		try(
			simulateData(
				coefs,
				N = 40,
				sig_eps_sq = 0.5,
				sig_eps_c_sq = 0.5,
				seed = 3e9
			),
			silent = TRUE
		)
	)
	expect_error(
		simulateDataCore(
			N = 40,
			T = 4,
			G = 3,
			d = 2,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			beta = coefs$beta,
			seed = 3e9
		),
		"integer.max",
		fixed = TRUE
	)
})

test_that("Group F: genCoefs() and genCoefsCore() reject 3e9", {
	expect_error(
		genCoefs(G = 3, T = 4, d = 2, density = 0.5, eff_size = 1, seed = 3e9),
		"integer.max",
		fixed = TRUE
	)
	expect_no_warning(
		try(
			genCoefs(
				G = 3,
				T = 4,
				d = 2,
				density = 0.5,
				eff_size = 1,
				seed = 3e9
			),
			silent = TRUE
		)
	)
	expect_error(
		genCoefsCore(
			G = 3,
			T = 4,
			d = 2,
			density = 0.5,
			eff_size = 1,
			seed = 3e9
		),
		"integer.max",
		fixed = TRUE
	)
})

test_that("Group G: fetwfeWithSimulatedData() still partial-matches", {
	res <- suppressWarnings(suppressMessages(fetwfeWithSimulatedData(
		sim,
		se_type = "conserv",
		ci_type = "point",
		fusion_structure = "event"
	)))
	expect_identical(res$se_type, "conservative")
	expect_identical(res$ci_type, "pointwise")
	expect_identical(res$fusion_structure, "event_study")
})

test_that("Group G: betwfeWithSimulatedData() still partial-matches", {
	res <- suppressWarnings(suppressMessages(betwfeWithSimulatedData(
		sim,
		se_type = "conserv",
		ci_type = "point"
	)))
	expect_identical(res$se_type, "conservative")
	expect_identical(res$ci_type, "pointwise")
})

test_that("Group G: etwfeWithSimulatedData() still partial-matches", {
	res <- suppressWarnings(suppressMessages(etwfeWithSimulatedData(
		sim,
		se_type = "conserv",
		ci_type = "point"
	)))
	expect_identical(res$se_type, "conservative")
	expect_identical(res$ci_type, "pointwise")
})

test_that("Group G: twfeCovsWithSimulatedData() still partial-matches", {
	res <- suppressWarnings(suppressMessages(twfeCovsWithSimulatedData(
		sim,
		se_type = "conserv",
		ci_type = "point"
	)))
	expect_identical(res$se_type, "conservative")
	expect_identical(res$ci_type, "pointwise")
})

test_that("Group G: a bad se_type still errors, from the core's match.arg()", {
	expect_error(
		fetwfeWithSimulatedData(sim, se_type = "bogus"),
		"should be one of",
		fixed = TRUE
	)
	expect_error(
		betwfeWithSimulatedData(sim, se_type = "bogus"),
		"should be one of",
		fixed = TRUE
	)
	expect_error(
		etwfeWithSimulatedData(sim, se_type = "bogus"),
		"should be one of",
		fixed = TRUE
	)
	expect_error(
		twfeCovsWithSimulatedData(sim, se_type = "bogus"),
		"should be one of",
		fixed = TRUE
	)
})

test_that("Group H: a bad simulated_obj now outranks a bad se_type", {
	# .unpack_simulated_obj() runs before the core's match.arg().
	expect_error(
		fetwfeWithSimulatedData(list(a = 1), se_type = "bogus"),
		"must be an object of class 'FETWFE_simulated'",
		fixed = TRUE
	)
})

test_that("Group I: simultaneousCIs() reports the range error itself", {
	expect_error(
		simultaneousCIs(fit, method = "bootstrap", seed = 3e9),
		"integer.max",
		fixed = TRUE
	)
	expect_error(
		simultaneousCIs(fit, method = "bootstrap", B = 3e9),
		"integer.max",
		fixed = TRUE
	)
})

test_that("Group I: debiasedATT() reports the range error itself", {
	expect_error(
		debiasedATT(fit, method = "bootstrap", B = 3e9),
		"integer.max",
		fixed = TRUE
	)
})
