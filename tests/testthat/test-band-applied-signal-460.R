library(testthat)
library(fetwfe)

# Tests for `fit$catt_band_applied` and `attr(eventStudy(fit), "band_applied")`,
# which record whether each family's simultaneous band was actually applied
# (`fit$ci_type` keeps the user's request).
# Rules: assert signals literally (`expect_true`/`expect_false`, never `isTRUE()`,
# which collapses `NULL` and `FALSE`); use `fixed = TRUE` on every rendered-literal
# assertion (`[pointwise 95% CI]` is a regex character class); assert headers per
# line so swapped family headers fail.

skip_on_cran()

.render_print <- function(x, ...) {
	capture.output(print(x, ...))
}

.render_summary <- function(x, ...) {
	capture.output(print(summary(x, ...)))
}

.expect_absent <- function(lines, literal) {
	expect_false(any(grepl(literal, lines, fixed = TRUE)))
}

# Match the unique line starting with `prefix` (`startsWith` is fixed + anchored).
.expect_header <- function(lines, prefix, literal) {
	hits <- which(startsWith(lines, prefix))
	expect_length(hits, 1L)
	expect_match(lines[hits[1]], literal, fixed = TRUE)
}

.CATT_HEADER <- "Cohort Average Treatment Effects (CATT)"
.ES_HEADER <- "Event-Study Average Treatment Effects"
.CATT_PREVIEW <- "CATT (preview)"
.ES_PREVIEW <- "Event Study (preview)"
.POINTWISE <- "[pointwise 95% CI]"
.SIMULTANEOUS <- "[simultaneous 95% CI]"

# High-dim `gls = FALSE` fixture (p = 274 > N*T = 192, `calc_ses = FALSE`;
# mirrors `test-print-highdim-diagnostics-326.R`): neither band applies.
.bas460_hd_fit <- local({
	set.seed(5)
	d <- 10L
	N <- 24L
	T <- 8L
	adopt <- c(2L, 4L, 7L)
	covs <- matrix(stats::rnorm(N * d), N, d)
	cou <- c(
		rep(0L, N - 18L),
		rep(adopt[1], 6),
		rep(adopt[2], 6),
		rep(adopt[3], 6)
	)
	eff <- stats::setNames(c(0.5, 2, 3.5), as.character(adopt))
	panel <- do.call(
		rbind,
		lapply(seq_len(N), function(i) {
			g <- cou[i]
			df <- data.frame(
				unit = sprintf("u%02d", i),
				year = 1:T,
				treat = as.integer(g > 0 & (1:T) >= g)
			)
			for (j in 1:d) {
				df[[paste0("x", j)]] <- covs[i, j]
			}
			df$y <- 0.3 *
				(1:T) /
				T +
				(if (g > 0) eff[[as.character(g)]] else 0) *
					df$treat +
				0.2 * covs[i, 1] +
				stats::rnorm(T, 0, 0.4)
			df
		})
	)
	fetwfe(
		pdata = panel,
		time_var = "year",
		unit_var = "unit",
		treatment = "treat",
		covs = paste0("x", 1:10),
		response = "y",
		q = 0.5,
		verbose = FALSE,
		gls = FALSE
	)
})

# Fixed-p fixture (p = 50 < N*T = 600; mirrors
# `test-print-highdim-diagnostics-326.R`): both bands apply.
.bas460_fp_sim <- local({
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 1)
	simulateData(cf, N = 120, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = 1)
})

.bas460_fp_fit <- function(...) {
	fetwfe(
		pdata = .bas460_fp_sim$pdata,
		time_var = .bas460_fp_sim$time_var,
		unit_var = .bas460_fp_sim$unit_var,
		treatment = .bas460_fp_sim$treatment,
		response = .bas460_fp_sim$response,
		covs = .bas460_fp_sim$covs,
		q = 0.5,
		verbose = FALSE,
		...
	)
}

test_that("a fit with neither band applied prints two pointwise headers (#460)", {
	fit <- .bas460_hd_fit

	expect_false(fit$catt_band_applied)
	expect_false(attr(eventStudy(fit), "band_applied"))
	# `ci_type` retains the user's request.
	expect_identical(fit$ci_type, "simultaneous")
	expect_true(all(is.na(fit$catt_df$ci_low)))

	out <- .render_print(fit)
	.expect_absent(out, "simultaneous")
	.expect_header(out, .CATT_HEADER, .POINTWISE)
	.expect_header(out, .ES_HEADER, .POINTWISE)
})

test_that("the summary path renders the same two pointwise headers (#460)", {
	out <- .render_summary(.bas460_hd_fit)

	.expect_absent(out, "simultaneous")
	.expect_header(out, .CATT_PREVIEW, .POINTWISE)
	.expect_header(out, .ES_PREVIEW, .POINTWISE)
})

# `.summary_estimator_output()` subsets via a `keep` whitelist.
test_that("summary() carries catt_band_applied through the keep whitelist (#460)", {
	s <- summary(.bas460_hd_fit)
	expect_true("catt_band_applied" %in% names(s))
	expect_false(s$catt_band_applied)
	expect_identical(s$ci_type, "simultaneous")
})

# Positive control: catches `.band_label()` hardcoded to `"pointwise"`.
test_that("a fit with both bands applied prints two simultaneous headers (#460)", {
	skip_if_not_installed("lme4")
	fit <- .bas460_fp_fit()

	expect_true(fit$catt_band_applied)
	expect_true(attr(eventStudy(fit), "band_applied"))

	out <- .render_print(fit)
	.expect_header(out, .CATT_HEADER, .SIMULTANEOUS)
	.expect_header(out, .ES_HEADER, .SIMULTANEOUS)

	out_s <- .render_summary(fit)
	.expect_header(out_s, .CATT_PREVIEW, .SIMULTANEOUS)
	.expect_header(out_s, .ES_PREVIEW, .SIMULTANEOUS)
})

test_that("ci_type = 'pointwise' sets neither signal and labels both headers (#460)", {
	skip_if_not_installed("lme4")
	fit <- .bas460_fp_fit(ci_type = "pointwise")

	expect_false(fit$catt_band_applied)
	expect_false(attr(eventStudy(fit), "band_applied"))
	expect_identical(fit$ci_type, "pointwise")

	out <- .render_print(fit)
	.expect_absent(out, "simultaneous")
	.expect_header(out, .CATT_HEADER, .POINTWISE)
	.expect_header(out, .ES_HEADER, .POINTWISE)
})

# `calc_ses = TRUE` with cohort band forced NULL: `catt_df` holds finite
# pointwise bounds while event-study band still applies (families disagree).
test_that("a calc_ses fit whose cohort band failed labels only that header pointwise (#460)", {
	skip_if_not_installed("lme4")
	fit <- with_mocked_bindings(
		.bas460_fp_fit(),
		.apply_simultaneous_catt_band = function(x, alpha, has_valid_ses) NULL,
		.package = "fetwfe"
	)

	expect_identical(fit$ci_type, "simultaneous")
	expect_true(fit$internal$calc_ses)
	expect_false(fit$catt_band_applied)
	expect_true(all(is.finite(fit$catt_df$ci_low)))
	expect_true(all(is.finite(fit$catt_df$ci_high)))
	expect_true(attr(eventStudy(fit), "band_applied"))

	out <- .render_print(fit)
	.expect_header(out, .CATT_HEADER, .POINTWISE)
	.expect_header(out, .ES_HEADER, .SIMULTANEOUS)

	out_s <- .render_summary(fit)
	.expect_header(out_s, .CATT_PREVIEW, .POINTWISE)
	.expect_header(out_s, .ES_PREVIEW, .SIMULTANEOUS)
})

# On `p >= N*T` `ci_type = "simultaneous"` fits with SEs, the caveat uses
# "post-selection intervals" when no band applied vs "this band" when applied.
test_that("the #433 caveat renames its subject when no band was applied (#460)", {
	skip_on_cran()

	# High-dim non-degenerate (p = 356 > N*T = 300, calc_ses = TRUE;
	# mirrors `test-highdim-postselection-band-warning-433.R`).
	sim <- simulateData(
		genCoefs(G = 3, T = 5, d = 20, density = 0.08, eff_size = 6, seed = 11),
		N = 60,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1001
	)

	no_band <- with_mocked_bindings(
		suppressWarnings(betwfeWithSimulatedData(sim)),
		.apply_simultaneous_catt_band = function(x, alpha, has_valid_ses) NULL,
		.package = "fetwfe"
	)
	expect_true(no_band$calc_ses)
	expect_false(no_band$catt_band_applied)
	expect_true(no_band$p >= no_band$N * no_band$T)

	out_no_band <- suppressWarnings(.render_print(no_band))
	expect_true(any(grepl(
		"these are post-selection intervals",
		out_no_band,
		fixed = TRUE
	)))
	.expect_absent(out_no_band, "this band is the post-selection fallback")

	band <- suppressWarnings(betwfeWithSimulatedData(sim))
	expect_true(band$catt_band_applied)

	out_band <- suppressWarnings(.render_print(band))
	expect_true(any(grepl(
		"this band is the post-selection fallback",
		out_band,
		fixed = TRUE
	)))
	.expect_absent(out_band, "these are post-selection intervals")
})

# Guard against `.truncate_event_study()` dropping `band_applied` (e.g. if it
# rebuilds columns); assert TRUE directly, not equality with input.
test_that("the event-study band_applied attribute survives truncation (#460)", {
	skip_if_not_installed("lme4")
	fit <- local({
		cf <- genCoefs(
			G = 3,
			T = 12,
			d = 2,
			density = 0.5,
			eff_size = 2,
			seed = 1
		)
		sim <- simulateData(
			cf,
			N = 200,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 1
		)
		fetwfe(
			pdata = sim$pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			q = 0.5,
			verbose = FALSE
		)
	})

	es <- eventStudy(fit)
	# Ensure `nrow(es)` exceeds `print()`'s default `max_event_times = 10`.
	expect_gt(nrow(es), 10L)
	expect_true(attr(es, "band_applied"))

	truncated <- fetwfe:::.truncate_event_study(es, 10L)
	expect_identical(nrow(truncated), 10L)
	expect_true(attr(truncated, "band_applied"))

	out <- .render_print(fit)
	.expect_header(out, .ES_HEADER, .SIMULTANEOUS)
})

# Unmocked family disagreement: bridge selects nothing so cohort band applies
# over zero SEs while `.finish_event_study()` skips the event-study band.
test_that("the two families disagree on the standard print fixture (#460)", {
	skip_if_not_installed("lme4")
	fit <- fetwfe(
		pdata = generate_panel_data(N = 30, T = 5, R = 2, seed = 123),
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		verbose = FALSE,
		lambda_selection = "bic"
	)

	expect_identical(fit$ci_type, "simultaneous")
	expect_true(fit$catt_band_applied)
	expect_false(attr(eventStudy(fit), "band_applied"))

	out <- .render_print(fit)
	.expect_header(out, .CATT_HEADER, .SIMULTANEOUS)
	.expect_header(out, .ES_HEADER, .POINTWISE)

	out_s <- .render_summary(fit)
	.expect_header(out_s, .CATT_PREVIEW, .SIMULTANEOUS)
	.expect_header(out_s, .ES_PREVIEW, .POINTWISE)
})

# C10 skips when `catt_band_applied` is FALSE (even with `ci_type = "simultaneous"`)
# and fires on the identical `catt_df` when flipped to TRUE.
test_that("C10 gates on the applied signal, not on ci_type (#460)", {
	skip_if_not_installed("lme4")
	fit <- with_mocked_bindings(
		.bas460_fp_fit(),
		.apply_simultaneous_catt_band = function(x, alpha, has_valid_ses) NULL,
		.package = "fetwfe"
	)
	expect_identical(fit$ci_type, "simultaneous")
	expect_false(fit$catt_band_applied)
	expect_true(all(is.finite(fit$catt_df$se) & fit$catt_df$se > 0))

	# Half-pointwise width violates C10 by construction.
	z <- stats::qnorm(1 - fit$alpha / 2)
	narrow <- fit
	narrow$catt_df$ci_low <- narrow$catt_df$estimate -
		0.5 * z * narrow$catt_df$se
	narrow$catt_df$ci_high <- narrow$catt_df$estimate +
		0.5 * z * narrow$catt_df$se

	expect_silent(fetwfe:::.validate_fetwfe(narrow))

	flipped <- narrow
	flipped$catt_band_applied <- TRUE
	expect_error(fetwfe:::.validate_fetwfe(flipped), "C10", fixed = TRUE)
})
