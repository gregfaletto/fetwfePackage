library(testthat)
library(fetwfe)

# Issue #439 (#366 part A2): coverage for the five rendering pieces shared by
# `.print_estimator_output()` and `.print_summary_estimator_output()` --
# `.se_qualifier()`, `.band_label()`, `.att_wald_ci()`, `.cat_preview_block()`
# and `.cat_model_details()`.
#
# WHY THIS FILE EXISTS. The consolidation is behavior-preserving, so none of
# these assertions goes red before the source change; that is what a guardrail
# is. Their value is measured instead by a mutation battery, and each group
# below names the mutation it defends against. Before #439 the suite could not
# distinguish a correct helper from a stubbed one: measured during plan review,
# `.band_label <- function(band_applied) "simultaneous"` (spelled
# `function(ci_type)` before #460 repurposed the parameter),
# `.se_qualifier <- function(se_type) ""`, and swapping the G and d rows of the
# Model Details block EACH left the entire suite green.
#
# ---------------------------------------------------------------------------
# `fixed = TRUE` IS MANDATORY ON EVERY RENDERED-LITERAL ASSERTION HERE.
#
# `expect_match()` and `grepl()` default to `fixed = FALSE`, and three of the
# literals this file pins contain regex metacharacters. Measured:
#
#   grepl("[pointwise 95% CI]", "...(CATT) [simultaneous 95% CI]:")   TRUE (!)
#   grepl("SE (cluster-robust) =", "...(SE (cluster-robust) = 0,...") FALSE (!)
#   grepl("  ... + 7 more cohorts.", "  ... + 7 more cohorts.")       FALSE (!)
#
# `[pointwise 95% CI]` is a CHARACTER CLASS, so as a regex it matches almost any
# non-empty string -- including output from the `.band_label -> "simultaneous"`
# mutation it is the only guard against. `(cluster-robust)` is a CAPTURE GROUP,
# so those presence assertions fail against correct output while their paired
# absence assertions pass by accident. The `+` in the footer is a QUANTIFIER, so
# that assertion cannot match its own expected text.
#
# Absence is asserted as `expect_false(any(grepl(..., fixed = TRUE)))` rather
# than `expect_no_match`, so the `fixed` argument is impossible to drop by
# inattention. `tests/testthat/test-class-helpers.R` uses the same convention.
# ---------------------------------------------------------------------------
#
# Panel-data fixture helpers (generate_panel_data, ...) live in
# tests/testthat/helper-panel-fixture.R and are sourced by testthat first (#91).

.render_print <- function(x, ...) {
	paste(capture.output(print(x, ...)), collapse = "\n")
}

.render_summary <- function(x, ...) {
	paste(capture.output(print(summary(x, ...))), collapse = "\n")
}

.expect_absent <- function(blob, literal) {
	expect_false(any(grepl(literal, blob, fixed = TRUE)))
}

# #460: since each preview header is labeled from its OWN family's
# applied-signal, both `[simultaneous 95% CI]` and `[pointwise 95% CI]` can
# appear in one rendered blob -- and routinely do on `.pdata_439`. A blob-level
# presence assertion is then satisfied by a mutant that SWAPS the two headers,
# so the header line has to be selected first and asserted on by itself.
# `startsWith()` rather than `grep()`: it is fixed-string AND anchored at once,
# so neither `fixed = TRUE` nor a `^` can be dropped by inattention.
.header_line <- function(blob, prefix) {
	lines <- strsplit(blob, "\n", fixed = TRUE)[[1]]
	hits <- which(startsWith(lines, prefix))
	expect_length(hits, 1L)
	lines[hits[1]]
}

# ------------------------------------------------------------------------------
# Shared fixtures. Defined up here, before any test_that() block, because
# testthat evaluates a file top to bottom: a block that references a fixture
# defined further down fails with "object not found".
# ------------------------------------------------------------------------------

# The standard fixture the print-method snapshots use. NOTE its degeneracy: the
# bridge selects nothing here, so `att_hat == att_se == 0` and the rendered ATT
# interval is [0.0000, 0.0000] at EVERY alpha. Fine for label assertions, and
# useless for any assertion about interval bounds -- see the alpha test below.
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

# The distinct-dimension fixture: N=40, T=6, G=3, d=1, p=41 -- five distinct
# values, versus G == d == 2 on every fixture predating #439. `covs = "cov1"`
# (one covariate, not two) is what makes d = 1. This call must stay
# byte-identical to `fit_distinct` in tests/testthat/test-print-method-snapshot.R,
# whose goldens lock the same Model Details lines group 3 asserts.
#
# It also has `att_se > 0`, which is what lets the alpha test below assert
# interval BOUNDS rather than just labels.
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

# ------------------------------------------------------------------------------
# Group 1: direct helper contracts.
#
# Defends against: any helper stubbed to a constant. These are the only
# assertions that see the helpers in isolation; everything below sees them
# through a call site, which is the distinction the mutation battery turns on.
# ------------------------------------------------------------------------------

test_that(".se_qualifier() returns the parenthetical, not a finished label", {
	expect_identical(fetwfe:::.se_qualifier("cluster"), " (cluster-robust)")
	expect_identical(fetwfe:::.se_qualifier("conservative"), " (conservative)")
	expect_identical(fetwfe:::.se_qualifier("default"), "")
	# Anything unrecognized falls through to the unqualified form rather than
	# erroring: `se_type` is validated at fit time (C8), so this is a rendering
	# helper's tolerance, not an input gate.
	expect_identical(fetwfe:::.se_qualifier("nonsense"), "")
	expect_identical(fetwfe:::.se_qualifier(NULL), "")

	# The leading space is load-bearing: the print caller composes
	# sprintf("  Std. Error%s: %.4f\n", ...), so dropping it would render
	# "Std. Error(cluster-robust):".
	expect_identical(
		sprintf("  Std. Error%s: %.4f\n", fetwfe:::.se_qualifier("cluster"), 1),
		"  Std. Error (cluster-robust): 1.0000\n"
	)
	# ...and the summary caller composes paste0("SE", .), with no space.
	expect_identical(
		paste0("SE", fetwfe:::.se_qualifier("cluster")),
		"SE (cluster-robust)"
	)
})

test_that(".band_label() takes the applied-signal and treats NULL as pointwise", {
	# #460: the argument is the family's own applied-signal (a logical), not
	# the fit's `ci_type` (a string). `ci_type` records what the user asked
	# for; these record what was applied, and the two families fail
	# independently.
	expect_identical(fetwfe:::.band_label(TRUE), "simultaneous")
	expect_identical(fetwfe:::.band_label(FALSE), "pointwise")
	# NULL is the no-signal case: an object serialized before #460, or an
	# older serialized object with no `ci_type` slot either. `"pointwise"` is the
	# CONSERVATIVE fallback, not an accurate one -- on an object whose band did
	# apply it understates the stored bounds' coverage, which is the safe
	# direction. See the helper's roxygen.
	expect_identical(fetwfe:::.band_label(NULL), "pointwise")
})

test_that(".att_wald_ci() computes the Wald interval and reads its alpha", {
	# Hand-computed rather than recomputed from the helper's own output: a
	# round-trip against `stats::qnorm` would hold by construction.
	expect_equal(
		fetwfe:::.att_wald_ci(2, 0.5, 0.05),
		c(2 - 1.959963984540054 * 0.5, 2 + 1.959963984540054 * 0.5),
		tolerance = 1e-12
	)
	# A DIFFERENT alpha must produce a different, wider interval. Without this
	# the helper could ignore `alpha` entirely.
	wide <- fetwfe:::.att_wald_ci(2, 0.5, 0.01)
	narrow <- fetwfe:::.att_wald_ci(2, 0.5, 0.05)
	expect_gt(wide[2] - wide[1], narrow[2] - narrow[1])
	expect_equal(
		narrow[2] - narrow[1],
		2 * stats::qnorm(1 - 0.05 / 2) * 0.5,
		tolerance = 1e-12
	)

	# Lower bound first.
	expect_lt(narrow[1], narrow[2])
	# NA `se` (a q >= 1 fit, where calc_ses is FALSE) propagates rather than
	# erroring -- the render paths print "[NA, NA]".
	expect_true(all(is.na(fetwfe:::.att_wald_ci(2, NA_real_, 0.05))))

	# The unnamed-return property, asserted with NAMED inputs. With unnamed
	# inputs this passes even with `unname()` deleted, and would be a vacuous
	# fixture: `unname()` is load-bearing at exactly one call site, the summary
	# one, where the inputs are `x$att["estimate"]` and `x$att["se"]`.
	expect_null(names(fetwfe:::.att_wald_ci(
		c(estimate = 0.5),
		c(se = 0.1),
		0.05
	)))
})

test_that(".cat_model_details() rejects a mis-named field instead of dropping a row", {
	ok <- list(N = 40, T = 6, G = 3, d = 1, p = 41)
	# Assert the ROWS, not just that nothing was thrown: an
	# `expect_silent(capture.output(...))` happy path passes on a helper that
	# emits nothing at all, which is the exact failure this block exists to
	# detect.
	out_ok <- capture.output(
		fetwfe:::.cat_model_details(ok, show_lambda = FALSE)
	)
	expect_length(out_ok, 6L) # header + 5 dimension rows
	expect_identical(out_ok[[1]], "Model Details:")

	# `sprintf("%d", NULL)` returns character(0) and `cat(character(0))` emits
	# nothing, so without the check this would print a Model Details block
	# silently missing the Units row.
	bad <- list(Ntotal = 40, T = 6, G = 3, d = 1, p = 41)
	expect_error(
		fetwfe:::.cat_model_details(bad, show_lambda = FALSE),
		"missing or non-scalar field\\(s\\): N"
	)
	# A present name bound to NULL is the case a names-only check MISSES, and
	# it is the one the print() caller can actually produce: that caller builds
	# `list(N = x$N, ...)` from fit slots, and `list(N = NULL)` retains the
	# name, so `setdiff(required, names(info))` would find nothing wrong while
	# the Units row silently vanished.
	null_valued <- list(N = NULL, T = 6, G = 3, d = 1, p = 41)
	expect_error(
		fetwfe:::.cat_model_details(null_valued, show_lambda = FALSE),
		"missing or non-scalar field\\(s\\): N"
	)
	# ...and the same shape on an optional field, which only bites when read.
	null_lambda <- c(ok, list(model_size = 1, lambda_star = NULL))
	expect_error(
		fetwfe:::.cat_model_details(null_lambda, show_lambda = TRUE),
		"missing or non-scalar field\\(s\\): lambda_star"
	)
	expect_silent(invisible(capture.output(
		fetwfe:::.cat_model_details(null_lambda, show_lambda = FALSE)
	)))

	# The two optional fields are required exactly when they are read.
	expect_error(
		fetwfe:::.cat_model_details(ok, show_lambda = TRUE),
		"missing or non-scalar field\\(s\\): model_size, lambda_star"
	)
	# Extra names are ignored -- this is what lets the summary caller pass
	# `model_info` (which also carries R / sig_eps_sq / sig_eps_c_sq) unadapted.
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
	# `n_discarded` deliberately unset: without the guard, `sprintf(fmt, NULL)`
	# returns character(0) and the footer vanishes silently -- in the helper
	# whose entire purpose is that footer.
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

# ------------------------------------------------------------------------------
# Group 2: the label branches, end to end, on BOTH render paths.
#
# Defends against: `.band_label()` stubbed to "simultaneous" and
# `.se_qualifier()` stubbed to "" -- each of which left the whole suite green
# before this file existed, because all ten snapshot goldens are the "default"
# se_type and the "simultaneous" ci_type. Also defends against a branch swap
# inside `.se_qualifier()`, via the paired absence assertions.
# ------------------------------------------------------------------------------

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
	# #460: this fit pins BOTH branches of `.band_label()` in one render, and
	# they land on different headers. `.pdata_439` is degenerate -- the bridge
	# selects nothing, so `.finish_event_study()`'s LOCAL `calc_ses` is FALSE
	# and the event-study band is never requested -- while the cohort band
	# applies over an all-zero `catt_df$se`. Assert per HEADER LINE, never on
	# the blob: both literals are present either way, so a blob-level pair of
	# presence assertions is green under a mutant that swaps the two headers.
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
	# Without this, `.att_wald_ci()` ignoring its `alpha` and hard-coding 0.05
	# is byte-identical at both rendering call sites: measured, nothing else in
	# the repo renders a print or summary path at a non-default alpha. The broom
	# site is covered by test-broom-methods.R's conf.level test.
	#
	# TWO THINGS MAKE THIS BITE, and an earlier version of this test had
	# neither:
	#
	# 1. The BOUNDS are asserted, not the label. The `NN% CI` label comes from
	#    `ci_pct` in the caller, NOT from `.att_wald_ci()`, so an alpha-ignoring
	#    helper would still render "90% CI:" -- with the 95% numbers beside it.
	# 2. The fixture has `att_se > 0`. The group-2 fixture above has
	#    `att_hat = att_se = 0` (the bridge selects nothing), so its interval is
	#    [0.0000, 0.0000] at every alpha and no assertion on it can discriminate.
	#
	# The expected bounds are REBUILT from the fit's own slots rather than
	# hard-coded as rendered digits. Hard-coding "[-0.4566, 0.0489]" would pin
	# four decimals of a number that comes out of solve()/qr(), in a test that
	# -- unlike the snapshot goldens -- does NOT skip under `--as-cran`, so a
	# last-digit difference on another BLAS or a BIC grid-selection flip would
	# fail on CRAN's machines.
	#
	# This is not a round-trip tautology. `.att_wald_ci()` is not used to build
	# the expectation: `stats::qnorm` is applied here to the alpha the caller
	# passed, so an `.att_wald_ci()` that ignored its alpha renders the 95%
	# numbers under a 90% label and mismatches. Group 1 pins the arithmetic
	# itself against hand-computed values.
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
	expect_gt(fit_10$att_se, 0) # guard: the assertion is vacuous if se == 0
	# Guard: the two levels must actually differ, or nothing below discriminates.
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
	# The exact failure an alpha-ignoring helper would produce: the 90% label
	# beside the 95% numbers.
	.expect_absent(out_10, paste0("  90% CI:    ", expected_ci(fit_05)))

	sum_05 <- .render_summary(fit_05)
	expect_match(sum_05, paste0("95% CI = ", expected_ci(fit_05)), fixed = TRUE)

	sum_10 <- .render_summary(fit_10)
	expect_match(sum_10, paste0("90% CI = ", expected_ci(fit_10)), fixed = TRUE)
	expect_match(sum_10, "[simultaneous 90% CI]", fixed = TRUE)
	.expect_absent(sum_10, paste0("90% CI = ", expected_ci(fit_05)))
})

# ------------------------------------------------------------------------------
# Group 3: Model Details on a fixture with all five dimensions distinct.
#
# Defends against: a G/d (or N/T, or any other) transposition in
# `.cat_model_details()`. Every snapshot fixture predating #439 had G == d == 2,
# so a G/d swap rendered identically and the whole suite stayed green.
#
# `.pdata_distinct_439` / `.fit_distinct_439` are defined in the shared-fixtures
# section at the top of this file, since the alpha test in group 2 needs them
# too.
# ------------------------------------------------------------------------------

test_that("the distinct-dimension fixture really has five distinct dimensions", {
	# Asserted first and separately so that if a future change to
	# `generate_panel_data()` alters the realized cohort count, this fails as a
	# FIXTURE problem rather than silently degrading into a G == d fixture that
	# proves nothing.
	#
	# `expect_equal`, not `expect_identical`: `x$G` and `x$p` are doubles while
	# `x$N`, `x$T` and `x$d` are integers, so the identical form would fail on
	# type and read as a broken assertion.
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
		# A G/d transposition would render these instead.
		.expect_absent(blob, "  Treated cohorts (G) : 1")
		.expect_absent(blob, "  Covariates (d)      : 3")
		# ...and an N/T transposition these.
		.expect_absent(blob, "  Units (N)           : 6")
		.expect_absent(blob, "  Time periods (T)    : 40")
	}
})

# ------------------------------------------------------------------------------
# Group 4: all FOUR truncation footers.
#
# Defends against: `.cat_preview_block()` ignoring its `more_fmt` argument. The
# four literals vary on two axes at once -- "and" vs "+" (print vs summary) and
# "cohorts" vs "event times" (CATT vs event study) -- so a helper that
# hard-coded any one of them renders plausible output at the wrong site.
#
# Before #439 only the two PRINT-side footers were pinned anywhere in the repo
# (test-class-helpers.R and test-event-study-in-display-138.R). The two
# summary-side literals were pinned nowhere and reached by nothing.
# ------------------------------------------------------------------------------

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
	# `summary.<class>()` exposes neither `max_cohorts` nor `max_event_times`,
	# and `.summary_estimator_output()` hard-codes 20 for both, so the only
	# public route to these two footers is a fit with more than 20 cohorts or
	# event times -- measured at ~10s. Setting the attributes on a real summary
	# object reaches them at no cost and still runs the REAL
	# `print.summary.fetwfe()` -> `.print_summary_estimator_output()` ->
	# `.cat_preview_block()` with the real `more_fmt` argument, which is the
	# thing under test.
	#
	# NOTE: these two objects are internally INCONSISTENT on purpose. The real
	# `.truncate_catt()` sets `truncated` and then subsets the frame; here the
	# frame is unsubsetted and the count is invented, so the table above the
	# footer disagrees with the footer. They can pin ONLY the footer literal --
	# do not extend them into any assertion relating the table to the footer.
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
