library(testthat)
library(fetwfe)

# Tests for the five shared `print()` / `summary()` rendering helpers:
# `.se_qualifier()`, `.band_label()`, `.att_wald_ci()`, `.cat_preview_block()`,
# and `.cat_model_details()`.
# Every rendered-literal assertion uses `fixed = TRUE`: `[pointwise 95% CI]` is
# a regex character class, `(cluster-robust)` a capture group, and `+` a
# quantifier. Panel fixture helpers live in `helper-panel-fixture.R`.

.render_print <- function(x, ...) {
	paste(capture.output(print(x, ...)), collapse = "\n")
}

.render_summary <- function(x, ...) {
	paste(capture.output(print(summary(x, ...))), collapse = "\n")
}

.expect_absent <- function(blob, literal) {
	expect_false(any(grepl(literal, blob, fixed = TRUE)))
}

# Select the unique header line starting with `prefix` (`startsWith` is fixed
# and anchored) so per-family simultaneous/pointwise swaps cannot pass.
.header_line <- function(blob, prefix) {
	lines <- strsplit(blob, "\n", fixed = TRUE)[[1]]
	hits <- which(startsWith(lines, prefix))
	expect_length(hits, 1L)
	lines[hits[1]]
}

# Standard snapshot fixture (degenerate: bridge selects nothing so `att_se == 0`;
# use `.fit_distinct_439` below for non-zero interval bounds).
.pdata_439 <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

.fit_439 <- function(...) {
	fetwfe(
		pdata = .pdata_439,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		verbose = FALSE,
		lambda_selection = "bic",
		...
	)
}

# Distinct-dimension fixture (`N = 40, T = 6, G = 3, d = 1, p = 41`, `att_se > 0`);
# kept identical to `fit_distinct` in `test-print-method-snapshot.R`.
.pdata_distinct_439 <- generate_panel_data(N = 40, T = 6, R = 3, seed = 123)

.fit_distinct_at <- function(alpha = 0.05) {
	fetwfe(
		pdata = .pdata_distinct_439,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = "cov1",
		verbose = FALSE,
		lambda_selection = "bic",
		alpha = alpha
	)
}

skip_if_not_installed("lme4")
.fit_distinct_439 <- .fit_distinct_at()

# --- Group 1: direct helper contracts ----------------------------------------

test_that(".se_qualifier() returns the parenthetical, not a finished label", {
	expect_identical(fetwfe:::.se_qualifier("cluster"), " (cluster-robust)")
	expect_identical(fetwfe:::.se_qualifier("conservative"), " (conservative)")
	expect_identical(
		fetwfe:::.se_qualifier("conservative", NULL),
		" (conservative)"
	)
	expect_identical(fetwfe:::.se_qualifier("default"), "")
	# Unrecognized `se_type` falls through to `""` (validation runs at fit time).
	expect_identical(fetwfe:::.se_qualifier("nonsense"), "")
	expect_identical(fetwfe:::.se_qualifier(NULL), "")

	# Leading space is load-bearing for both `print()` and `summary()` callers.
	expect_identical(
		sprintf("  Std. Error%s: %.4f\n", fetwfe:::.se_qualifier("cluster"), 1),
		"  Std. Error (cluster-robust): 1.0000\n"
	)
	expect_identical(
		paste0("SE", fetwfe:::.se_qualifier("cluster")),
		"SE (cluster-robust)"
	)
})

test_that(".band_label() takes the applied-signal and treats NULL as pointwise", {
	expect_identical(fetwfe:::.band_label(TRUE), "simultaneous")
	expect_identical(fetwfe:::.band_label(FALSE), "pointwise")
	# Missing signal (`NULL`) falls back conservatively to `"pointwise"`.
	expect_identical(fetwfe:::.band_label(NULL), "pointwise")
})

test_that(".att_wald_ci() computes the Wald interval and reads its alpha", {
	expect_equal(
		fetwfe:::.att_wald_ci(2, 0.5, 0.05),
		c(2 - 1.959963984540054 * 0.5, 2 + 1.959963984540054 * 0.5),
		tolerance = 1e-12
	)
	wide <- fetwfe:::.att_wald_ci(2, 0.5, 0.01)
	narrow <- fetwfe:::.att_wald_ci(2, 0.5, 0.05)
	expect_gt(wide[2] - wide[1], narrow[2] - narrow[1])
	expect_equal(
		narrow[2] - narrow[1],
		2 * stats::qnorm(1 - 0.05 / 2) * 0.5,
		tolerance = 1e-12
	)

	expect_lt(narrow[1], narrow[2])
	# `NA` `se` propagates without erroring.
	expect_true(all(is.na(fetwfe:::.att_wald_ci(2, NA_real_, 0.05))))

	# Pass named inputs (as `summary()` does) so `unname()` is exercised.
	expect_null(names(fetwfe:::.att_wald_ci(
		c(estimate = 0.5),
		c(se = 0.1),
		0.05
	)))
})

test_that(".cat_model_details() rejects a mis-named field instead of dropping a row", {
	ok <- list(N = 40, T = 6, G = 3, d = 1, p = 41)
	out_ok <- capture.output(
		fetwfe:::.cat_model_details(ok, show_lambda = FALSE)
	)
	expect_length(out_ok, 6L)
	expect_identical(out_ok[[1]], "Model Details:")

	# Missing or NULL-valued fields must error (`sprintf("%d", NULL)` drops rows).
	bad <- list(Ntotal = 40, T = 6, G = 3, d = 1, p = 41)
	expect_error(
		fetwfe:::.cat_model_details(bad, show_lambda = FALSE),
		"missing or non-scalar field\\(s\\): N"
	)
	# Named NULL field (what `list(N = x$N)` produces when a slot is absent).
	null_valued <- list(N = NULL, T = 6, G = 3, d = 1, p = 41)
	expect_error(
		fetwfe:::.cat_model_details(null_valued, show_lambda = FALSE),
		"missing or non-scalar field\\(s\\): N"
	)
	null_lambda <- c(ok, list(model_size = 1, lambda_star = NULL))
	expect_error(
		fetwfe:::.cat_model_details(null_lambda, show_lambda = TRUE),
		"missing or non-scalar field\\(s\\): lambda_star"
	)
	expect_silent(invisible(capture.output(
		fetwfe:::.cat_model_details(null_lambda, show_lambda = FALSE)
	)))

	expect_error(
		fetwfe:::.cat_model_details(ok, show_lambda = TRUE),
		"missing or non-scalar field\\(s\\): model_size, lambda_star"
	)
	# Extra fields in `summary()`'s `model_info` are ignored.
	extra <- c(ok, list(R = 3, sig_eps_sq = 1, sig_eps_c_sq = 0.5))
	out <- capture.output(fetwfe:::.cat_model_details(
		extra,
		show_lambda = FALSE
	))
	expect_true(any(grepl("  Units (N)           : 40", out, fixed = TRUE)))
})

test_that(".cat_preview_block() rejects a truncated frame with no discard count", {
	df <- data.frame(cohort = "2", estimate = 1)
	attr(df, "truncated") <- TRUE
	# Unset `n_discarded` must error rather than dropping the footer silently.
	expect_error(
		fetwfe:::.cat_preview_block(df, "H:\n", "  ... and %d more cohorts.\n"),
		"`n_discarded` is missing or not a scalar"
	)

	attr(df, "n_discarded") <- 4L
	out <- capture.output(
		fetwfe:::.cat_preview_block(df, "H:\n", "  ... and %d more cohorts.\n")
	)
	expect_true(any(grepl("  ... and 4 more cohorts.", out, fixed = TRUE)))
})

# --- Group 2: label branches on both render paths ----------------------------

test_that("se_type = 'cluster' and ci_type = 'pointwise' are rendered on both paths", {
	fit <- .fit_439(se_type = "cluster", ci_type = "pointwise")

	out_print <- .render_print(fit)
	expect_match(out_print, "  Std. Error (cluster-robust): ", fixed = TRUE)
	expect_match(out_print, "[pointwise 95% CI]", fixed = TRUE)
	.expect_absent(out_print, "[simultaneous 95% CI]")
	.expect_absent(out_print, " (conservative)")

	out_summary <- .render_summary(fit)
	expect_match(out_summary, "(SE (cluster-robust) = ", fixed = TRUE)
	expect_match(out_summary, "[pointwise 95% CI]", fixed = TRUE)
	.expect_absent(out_summary, "[simultaneous 95% CI]")
	.expect_absent(out_summary, " (conservative)")
})

test_that("se_type = 'conservative' is rendered on both paths", {
	fit <- .fit_439(se_type = "conservative")

	out_print <- .render_print(fit)
	expect_match(out_print, "  Std. Error (conservative): ", fixed = TRUE)
	.expect_absent(out_print, " (cluster-robust)")
	# Degenerate `.pdata_439` applies cohort band over zero SEs, not event-study band.
	expect_match(
		.header_line(out_print, "Cohort Average Treatment Effects (CATT)"),
		"[simultaneous 95% CI]",
		fixed = TRUE
	)
	expect_match(
		.header_line(out_print, "Event-Study Average Treatment Effects"),
		"[pointwise 95% CI]",
		fixed = TRUE
	)

	out_summary <- .render_summary(fit)
	expect_match(out_summary, "(SE (conservative) = ", fixed = TRUE)
	.expect_absent(out_summary, " (cluster-robust)")
	expect_match(
		.header_line(out_summary, "CATT (preview)"),
		"[simultaneous 95% CI]",
		fixed = TRUE
	)
	expect_match(
		.header_line(out_summary, "Event Study (preview)"),
		"[pointwise 95% CI]",
		fixed = TRUE
	)
})

test_that("se_type = 'conservative' with indep_counts is not labeled conservative (#565)", {
	fit <- .fit_439(se_type = "conservative", indep_counts = c(10L, 10L, 10L))
	expect_true(fit$indep_counts_used)

	out_print <- .render_print(fit)
	expect_match(out_print, "  Std. Error: ", fixed = TRUE)
	.expect_absent(out_print, " (conservative)")

	out_summary <- .render_summary(fit)
	expect_match(out_summary, "(SE = ", fixed = TRUE)
	.expect_absent(out_summary, " (conservative)")
})

test_that("the default se_type renders an unqualified Std. Error on both paths", {
	fit <- .fit_439()

	out_print <- .render_print(fit)
	expect_match(out_print, "  Std. Error: ", fixed = TRUE)
	.expect_absent(out_print, " (cluster-robust)")
	.expect_absent(out_print, " (conservative)")

	out_summary <- .render_summary(fit)
	expect_match(out_summary, "(SE = ", fixed = TRUE)
	.expect_absent(out_summary, " (cluster-robust)")
	.expect_absent(out_summary, " (conservative)")
})

test_that("a non-default alpha changes the rendered ATT BOUNDS, not just the label", {
	# Assert rendered bounds (not just the `90% CI` label) on `.fit_distinct_439`
	# (`att_se > 0`), rebuilt from fit slots with `stats::qnorm`, not `.att_wald_ci()`.
	expected_ci <- function(fit) {
		z <- stats::qnorm(1 - fit$alpha / 2)
		sprintf(
			"[%.4f, %.4f]",
			fit$att_hat - z * fit$att_se,
			fit$att_hat + z * fit$att_se
		)
	}

	fit_05 <- .fit_distinct_439
	fit_10 <- .fit_distinct_at(alpha = 0.10)
	expect_gt(fit_10$att_se, 0)
	expect_false(identical(expected_ci(fit_05), expected_ci(fit_10)))

	out_05 <- .render_print(fit_05)
	expect_match(
		out_05,
		paste0("  95% CI:    ", expected_ci(fit_05)),
		fixed = TRUE
	)

	out_10 <- .render_print(fit_10)
	expect_match(
		out_10,
		paste0("  90% CI:    ", expected_ci(fit_10)),
		fixed = TRUE
	)
	expect_match(out_10, "[simultaneous 90% CI]", fixed = TRUE)
	# Catch alpha-ignoring helper rendering 95% bounds under a 90% label.
	.expect_absent(out_10, paste0("  90% CI:    ", expected_ci(fit_05)))

	sum_05 <- .render_summary(fit_05)
	expect_match(sum_05, paste0("95% CI = ", expected_ci(fit_05)), fixed = TRUE)

	sum_10 <- .render_summary(fit_10)
	expect_match(sum_10, paste0("90% CI = ", expected_ci(fit_10)), fixed = TRUE)
	expect_match(sum_10, "[simultaneous 90% CI]", fixed = TRUE)
	.expect_absent(sum_10, paste0("90% CI = ", expected_ci(fit_05)))
})

# --- Group 3: Model Details with five distinct dimensions --------------------

test_that("the distinct-dimension fixture really has five distinct dimensions", {
	dims <- c(
		.fit_distinct_439$N,
		.fit_distinct_439$T,
		.fit_distinct_439$G,
		.fit_distinct_439$d,
		.fit_distinct_439$p
	)
	expect_equal(dims, c(40, 6, 3, 1, 41))
	expect_length(unique(dims), 5L)
})

test_that("Model Details maps each dimension to its own label on both paths", {
	expected <- c(
		"  Units (N)           : 40",
		"  Time periods (T)    : 6",
		"  Treated cohorts (G) : 3",
		"  Covariates (d)      : 1",
		"  Features (p)        : 41"
	)
	for (blob in list(
		.render_print(.fit_distinct_439),
		.render_summary(.fit_distinct_439)
	)) {
		for (line in expected) {
			expect_match(blob, line, fixed = TRUE)
		}
		.expect_absent(blob, "  Treated cohorts (G) : 1")
		.expect_absent(blob, "  Covariates (d)      : 3")
		.expect_absent(blob, "  Units (N)           : 6")
		.expect_absent(blob, "  Time periods (T)    : 40")
	}
})

# --- Group 4: all four truncation footers ------------------------------------

test_that("the print path emits both of its truncation footers", {
	out_cohorts <- .render_print(.fit_distinct_439, max_cohorts = 1)
	expect_match(out_cohorts, "  ... and 2 more cohorts.", fixed = TRUE)
	.expect_absent(out_cohorts, "  ... + 2 more cohorts.")
	.expect_absent(out_cohorts, "more event times")

	out_es <- .render_print(.fit_distinct_439, max_event_times = 1)
	expect_match(out_es, "  ... and 4 more event times.", fixed = TRUE)
	.expect_absent(out_es, "  ... + 4 more event times.")
	.expect_absent(out_es, "more cohorts")
})

test_that("the summary path emits both of its truncation footers", {
	# `summary()` hardcodes truncation at 20, so set attributes directly to reach
	# `.cat_preview_block()`'s summary `more_fmt` literals. Table rows stay
	# unsubsetted here, so assert footer literals only.
	s_catt <- summary(.fit_distinct_439)
	attr(s_catt$catt, "truncated") <- TRUE
	attr(s_catt$catt, "n_discarded") <- 7L
	out_catt <- paste(capture.output(print(s_catt)), collapse = "\n")
	expect_match(out_catt, "  ... + 7 more cohorts.", fixed = TRUE)
	.expect_absent(out_catt, "  ... and 7 more cohorts.")
	.expect_absent(out_catt, "7 more event times")

	s_es <- summary(.fit_distinct_439)
	attr(s_es$event_study, "truncated") <- TRUE
	attr(s_es$event_study, "n_discarded") <- 4L
	out_es <- paste(capture.output(print(s_es)), collapse = "\n")
	expect_match(out_es, "  ... + 4 more event times.", fixed = TRUE)
	.expect_absent(out_es, "  ... and 4 more event times.")
	.expect_absent(out_es, "4 more cohorts")
})
