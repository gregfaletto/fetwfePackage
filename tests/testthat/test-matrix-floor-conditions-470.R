library(testthat)
library(fetwfe)

# Behavioral tests for matrix variance floors (`.floor_cluster_quad_diag()` and
# `.floor_variance_diag()`), covering `.fit_band_for_family()`'s warning/error
# re-raises outside `test-cluster_floor.R`'s lexical guardrail.
# Message assertions use `fixed = TRUE` (templates contain `(`, `)`, `.`, `-`)
# and closing-quote site anchors (`'simultaneous_cis_impl/Sigma'` vs
# `'simultaneous_cis_impl/Sigma_1'` share a prefix). Do not key on
# "Negative cluster-sandwich quadratic form", which also appears at scalar sites.

skip_on_cran()

.MFC470_SANDWICH <- "site 'assemble_joint_cov_var1/Sigma_1'"
.MFC470_SIGMA <- "site 'simultaneous_cis_impl/Sigma'"
.MFC470_SIGMA1 <- "site 'simultaneous_cis_impl/Sigma_1'"

.mfc470_orig <- fetwfe:::.recompute_gram_and_sandwich

# Caller-gated mock: negate `sandwich_full` only under `gate_fn` so earlier
# scalar floor sites in `.event_study_core()` / `getCohortATTsFinal()` do not
# fire first.
.mfc470_neg_sandwich <- function(gate_fn, scale) {
	function(...) {
		g <- .mfc470_orig(...)
		on_gate <- any(vapply(
			sys.calls(),
			function(cl) identical(deparse(cl[[1]])[1], gate_fn),
			logical(1)
		))
		if (on_gate && !is.null(g$sandwich_full)) {
			g$sandwich_full <- -scale * g$sandwich_full
		}
		g
	}
}

# Model-based branch mock: negates `gram_inv` (that branch ignores
# `sandwich_full`). Direct `simultaneousCIs()` calls this once, so no gate.
.mfc470_neg_gram <- function(...) {
	g <- .mfc470_orig(...)
	g$gram_inv <- -g$gram_inv
	g
}

.mfc470_cache <- new.env(parent = emptyenv())

.mfc470_build <- function(name) {
	sim <- simulateData(
		genCoefs(G = 3, T = 6, d = 2, density = 0.5, eff_size = 2, seed = 7),
		N = 200,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 7
	)
	switch(
		name,
		sim = sim,
		cluster = fetwfeWithSimulatedData(sim, se_type = "cluster"),
		default = fetwfeWithSimulatedData(sim, se_type = "default"),
		# Conservative branch requires `indep_counts = NA` (otherwise
		# `fetwfeWithSimulatedData()` sets `indep_counts_used = TRUE`).
		conservative = fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			indep_counts = NA,
			se_type = "conservative",
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq
		),
		stop("unknown fixture: ", name)
	)
}

.mfc470 <- function(name) {
	if (!exists(name, envir = .mfc470_cache, inherits = FALSE)) {
		assign(name, .mfc470_build(name), envir = .mfc470_cache)
	}
	get(name, envir = .mfc470_cache, inherits = FALSE)
}

.mfc470_skip <- function() {
	skip_if(
		packageVersion("testthat") < "3.2.0",
		"with_mocked_bindings() requires testthat >= 3.2.0"
	)
}

# Pins `for (w in pending_floor) warning(w)` in `.fit_band_for_family()`.
# Call bare under `warn = 2`: `suppressWarnings()` or a muffling handler
# defeats warnings-as-errors conversion.
test_that("warn = 2 eventStudy errors rather than downgrading the band (#470)", {
	.mfc470_skip()
	fit <- .mfc470("cluster")

	# Confirm simultaneous and pointwise bands differ on this fixture.
	ref <- eventStudy(fit)
	pw <- eventStudy(fit, ci_type = "pointwise")
	expect_false(isTRUE(all.equal(ref$ci_low, pw$ci_low)))

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)

	err <- testthat::with_mocked_bindings(
		tryCatch(eventStudy(fit), error = function(e) e),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".simultaneous_cis_impl",
			1
		),
		.package = "fetwfe"
	)
	expect_s3_class(err, "error")
	expect_true(grepl(.MFC470_SANDWICH, conditionMessage(err), fixed = TRUE))
	expect_true(grepl(
		"clipped to 0 (indices",
		conditionMessage(err),
		fixed = TRUE
	))
})

# Pins `if (!is.null(fatal)) stop(fatal)` in `.fit_band_for_family()`;
# on this fixture, `scale = 100` pushes `Sigma_1` diagonal below -1.
test_that("the catastrophic tier propagates out of a fetwfe() fit (#470)", {
	.mfc470_skip()
	sim <- .mfc470("sim")

	err <- testthat::with_mocked_bindings(
		tryCatch(
			fetwfeWithSimulatedData(sim, se_type = "cluster"),
			error = function(e) e
		),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".simultaneous_cis_impl",
			100
		),
		.package = "fetwfe"
	)
	expect_s3_class(err, "fetwfe_negative_variance_catastrophic")
	msg <- conditionMessage(err)
	expect_true(grepl(.MFC470_SANDWICH, msg, fixed = TRUE))
	expect_true(grepl("catastrophically negative", msg, fixed = TRUE))
	expect_true(grepl("entries below -1 (indices", msg, fixed = TRUE))
})

# Uses `family = "cohort"`: on `"event_study"`, the cohort-share variance
# remains, so the band does not collapse.
test_that("simultaneousCIs warns once and returns a collapsed band (#470)", {
	.mfc470_skip()
	fit <- .mfc470("cluster")

	# Confirm clean band has positive width before testing collapse.
	clean <- suppressMessages(simultaneousCIs(fit, family = "cohort"))
	expect_true(any(
		clean$ci$simultaneous_ci_high > clean$ci$simultaneous_ci_low
	))

	ws <- list()
	out <- testthat::with_mocked_bindings(
		withCallingHandlers(
			suppressMessages(simultaneousCIs(fit, family = "cohort")),
			warning = function(w) {
				ws[[length(ws) + 1L]] <<- w
				invokeRestart("muffleWarning")
			}
		),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".simultaneous_cis_impl",
			1
		),
		# No contribution of the cohort means, so the floored part is all there is.
		.fit_mean_if = function(x, sel_feat_inds) {
			matrix(0, 0, sum(sel_feat_inds %in% x$treat_inds))
		},
		.package = "fetwfe"
	)

	expect_length(ws, 1L)
	expect_s3_class(ws[[1]], "fetwfe_negative_variance_floored")
	msg <- conditionMessage(ws[[1]])
	expect_true(grepl(.MFC470_SANDWICH, msg, fixed = TRUE))
	expect_true(grepl("(indices 1, 2, 3;", msg, fixed = TRUE))

	# Returned `ci` has no `se` column, so check collapse via equal bounds.
	expect_true(is.data.frame(out$ci))
	expect_equal(out$ci$simultaneous_ci_low, out$ci$estimate)
	expect_equal(out$ci$simultaneous_ci_high, out$ci$estimate)
})

test_that(".fit_band_for_family() warns before it falls back to pointwise (#470, #719)", {
	floored <- structure(
		class = c("fetwfe_negative_variance_floored", "warning", "condition"),
		list(message = "floored", call = NULL)
	)
	testthat::with_mocked_bindings(
		.simultaneous_cis_impl = function(...) {
			warning(floored)
			stop("no valid correlation matrix")
		},
		expect_warning(
			band <- fetwfe:::.fit_band_for_family(NULL, "cohort", 0.05, 2L),
			class = "fetwfe_negative_variance_floored"
		),
		.package = "fetwfe"
	)
	expect_null(band)
})

# Gate on `.event_study_simultaneous_bounds`: fit-time precompute (`"cohort"`)
# stays clean while renderers (`"event_study"`) stay loud because
# `.event_study_quiet()` muffles only `fetwfe_highdim_postselection_band`.
test_that("print/summary stay loud on an event-study-only breakdown (#470)", {
	.mfc470_skip()
	sim <- .mfc470("sim")
	mock <- .mfc470_neg_sandwich(".event_study_simultaneous_bounds", 100)

	fit <- testthat::with_mocked_bindings(
		{
			ws <- list()
			f <- withCallingHandlers(
				fetwfeWithSimulatedData(sim, se_type = "cluster"),
				warning = function(w) {
					ws[[length(ws) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			)
			expect_length(ws, 0L)
			f
		},
		.recompute_gram_and_sandwich = mock,
		.package = "fetwfe"
	)

	testthat::with_mocked_bindings(
		{
			for (render in list(
				function() capture.output(print(fit)),
				function() capture.output(print(summary(fit)))
			)) {
				err <- tryCatch(render(), error = function(e) e)
				expect_s3_class(err, "fetwfe_negative_variance_catastrophic")
				expect_true(grepl(
					.MFC470_SANDWICH,
					conditionMessage(err),
					fixed = TRUE
				))
			}
			expect_true(is.data.frame(fit$catt_df))
			expect_true(is.data.frame(eventStudy(fit, ci_type = "pointwise")))
		},
		.recompute_gram_and_sandwich = mock,
		.package = "fetwfe"
	)
})

# Call bare under `warn = 2` (same no-muffle rule as the eventStudy() check).
test_that("warn = 2 makes the warning tier reach the renderers too (#470)", {
	.mfc470_skip()
	fit <- .mfc470("cluster")
	mock <- .mfc470_neg_sandwich(".event_study_simultaneous_bounds", 1)

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)

	testthat::with_mocked_bindings(
		{
			for (render in list(
				function() capture.output(print(fit)),
				function() capture.output(print(summary(fit)))
			)) {
				err <- tryCatch(render(), error = function(e) e)
				expect_s3_class(err, "error")
				expect_true(grepl(
					.MFC470_SANDWICH,
					conditionMessage(err),
					fixed = TRUE
				))
				expect_true(grepl(
					"clipped to 0 (indices",
					conditionMessage(err),
					fixed = TRUE
				))
			}
		},
		.recompute_gram_and_sandwich = mock,
		.package = "fetwfe"
	)
})

# Split out from print/summary so machines without Suggested `ggplot2` skip
# only `plot()`.
test_that("plot() stays loud on an event-study-only breakdown (#470)", {
	.mfc470_skip()
	skip_if_not_installed("ggplot2")
	fit <- .mfc470("cluster")

	err <- testthat::with_mocked_bindings(
		tryCatch(print(plot(fit, type = "event")), error = function(e) e),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".event_study_simultaneous_bounds",
			100
		),
		.package = "fetwfe"
	)
	expect_s3_class(err, "fetwfe_negative_variance_catastrophic")
	expect_true(grepl(.MFC470_SANDWICH, conditionMessage(err), fixed = TRUE))

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)
	err2 <- testthat::with_mocked_bindings(
		tryCatch(print(plot(fit, type = "event")), error = function(e) e),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".event_study_simultaneous_bounds",
			1
		),
		.package = "fetwfe"
	)
	expect_s3_class(err2, "error")
	expect_true(grepl(.MFC470_SANDWICH, conditionMessage(err2), fixed = TRUE))
})

# Model-based floors (`gram_inv` negated): exercises both `Sigma` (default)
# and `Sigma_1` (conservative with `indep_counts = NA`).
test_that("the model-based floors warn and still return a band (#470)", {
	.mfc470_skip()

	grab <- function(fit) {
		# Evaluate `fit` before mocking so lazy promise evaluation does not
		# build the fixture under the negated Gram inverse.
		force(fit)
		ws <- list()
		out <- testthat::with_mocked_bindings(
			withCallingHandlers(
				suppressMessages(simultaneousCIs(fit, family = "cohort")),
				warning = function(w) {
					ws[[length(ws) + 1L]] <<- w
					invokeRestart("muffleWarning")
				}
			),
			.recompute_gram_and_sandwich = .mfc470_neg_gram,
			.package = "fetwfe"
		)
		expect_length(ws, 1L)
		expect_s3_class(ws[[1]], "fetwfe_negative_variance_floored")
		expect_true(is.data.frame(out$ci))
		conditionMessage(ws[[1]])
	}

	msg_d <- grab(.mfc470("default"))
	expect_true(grepl(.MFC470_SIGMA, msg_d, fixed = TRUE))
	# Model-based diagonals use subject "variance", not the sandwich phrase.
	expect_true(grepl("Negative variance", msg_d, fixed = TRUE))

	fit_c <- .mfc470("conservative")
	expect_false(isTRUE(fit_c$indep_counts_used))
	msg_c <- grab(fit_c)
	expect_true(grepl(.MFC470_SIGMA1, msg_c, fixed = TRUE))

	# Anchored labels discriminate despite the Sigma / Sigma_1 prefix overlap.
	expect_false(grepl(.MFC470_SIGMA1, msg_d, fixed = TRUE))
	expect_false(grepl(.MFC470_SIGMA, msg_c, fixed = TRUE))
	expect_true(grepl("simultaneous_cis_impl/Sigma", msg_c, fixed = TRUE))
})

test_that("the model-based floors' errors name the pointwise remedy (#470, #672)", {
	.mfc470_skip()

	neg_gram_1e6 <- function(...) {
		g <- .mfc470_neg_gram(...)
		g$gram_inv <- 1e6 * g$gram_inv
		g
	}

	sites <- c(default = .MFC470_SIGMA, conservative = .MFC470_SIGMA1)
	for (nm in names(sites)) {
		fit <- .mfc470(nm)
		err <- testthat::with_mocked_bindings(
			tryCatch(
				simultaneousCIs(fit, family = "cohort"),
				error = function(e) e
			),
			.recompute_gram_and_sandwich = neg_gram_1e6,
			.package = "fetwfe"
		)
		expect_s3_class(err, "fetwfe_negative_variance_catastrophic")
		msg <- conditionMessage(err)
		expect_true(grepl(sites[[nm]], msg, fixed = TRUE), info = nm)
		expect_true(
			grepl("refit with ci_type = \"pointwise\"", msg, fixed = TRUE),
			info = nm
		)
	}
})

# Cross-estimator route check (`betwfe` through `.finalize_ci_type()`).
test_that("the catastrophic tier propagates on a non-fetwfe fit too (#470)", {
	.mfc470_skip()
	sim <- .mfc470("sim")

	err <- testthat::with_mocked_bindings(
		tryCatch(
			betwfeWithSimulatedData(sim, se_type = "cluster"),
			error = function(e) e
		),
		.recompute_gram_and_sandwich = .mfc470_neg_sandwich(
			".simultaneous_cis_impl",
			100
		),
		.package = "fetwfe"
	)
	expect_s3_class(err, "fetwfe_negative_variance_catastrophic")
	expect_true(grepl(.MFC470_SANDWICH, conditionMessage(err), fixed = TRUE))
})
