# Tests for the high-dimensional (`p >= N*T`) post-selection band warning (which
# exempts `fetwfe()` with `method = "bootstrap"`, `debiased.highdim.joint.thm`)
# and rendered notice.
# All text checks use `fixed = TRUE` (parentheses and `[...]` brackets are regex
# syntax) and unique anchors (avoiding shared `"unreliable"`). Warning counts
# use `capture_warnings()` + `expect_length()`.

# Lazy memoized fixtures (built only after `skip_on_cran()` in each test).
.hpb433_cache <- new.env(parent = emptyenv())

.hpb433_build <- function(name) {
	switch(
		name,
		# High-dim non-degenerate (`p = 356 > N*T = 300`, `calc_ses = TRUE`).
		sim = simulateData(
			genCoefs(
				G = 3,
				T = 5,
				d = 20,
				density = 0.08,
				eff_size = 6,
				seed = 11
			),
			N = 60,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			seed = 17
		),
		hd_betwfe = betwfeWithSimulatedData(.hpb433("sim")),
		hd_fetwfe = fetwfeWithSimulatedData(.hpb433("sim")),
		hd_betwfe_pointwise = betwfeWithSimulatedData(
			.hpb433("sim"),
			ci_type = "pointwise"
		),
		# p = 50 against N*T = 600.
		lo_sim = simulateData(
			genCoefs(
				G = 3,
				T = 5,
				d = 2,
				density = 0.5,
				eff_size = 2,
				seed = 7
			),
			N = 120,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 7
		),
		lo_betwfe = betwfeWithSimulatedData(.hpb433("lo_sim")),
		# High-dim degenerate (`p = 311 > N*T = 180`, all `catt_hats == 0`;
		# matches `test-degenerate-band-policy-429.R`).
		degen_sim = simulateData(
			genCoefs(
				G = 4,
				T = 6,
				d = 12,
				density = 0.5,
				eff_size = 2,
				seed = 422
			),
			N = 30,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 422
		),
		degen_betwfe = betwfeWithSimulatedData(.hpb433("degen_sim"), q = 0.5),
		# High-dim `gls = FALSE` (`p = 274 > N*T = 192`, `calc_ses = FALSE`;
		# matches `test-print-highdim-diagnostics-326.R`).
		gls_false_fetwfe = .hpb433_gls_false_fit(),
		stop("unknown fixture: ", name)
	)
}

.hpb433 <- function(name) {
	if (!exists(name, envir = .hpb433_cache, inherits = FALSE)) {
		assign(name, .hpb433_build(name), envir = .hpb433_cache)
	}
	get(name, envir = .hpb433_cache, inherits = FALSE)
}

.hpb433_gls_false_fit <- function() {
	set.seed(5)
	d <- 10L
	N <- 24L
	T_ <- 8L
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
				year = 1:T_,
				treat = as.integer(g > 0 & (1:T_) >= g)
			)
			for (j in 1:d) {
				df[[paste0("x", j)]] <- covs[i, j]
			}
			df$y <- 0.3 *
				(1:T_) /
				T_ +
				(if (g > 0) eff[[as.character(g)]] else 0) * df$treat +
				0.2 * covs[i, 1] +
				stats::rnorm(T_, 0, 0.4)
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
}

# Carried by both warning branches; distinguishes this from degenerate warning.
.HPB433_ANCHOR <- "no desparsified band"
.HPB433_REMEDY_OTHER <- "use a fetwfe() fit"
.HPB433_REMEDY_FETWFE <- "method = \"bootstrap\""
.HPB433_NOTICE <- "post-selection fallback"
.HPB433_CLASS <- "fetwfe_highdim_postselection_band"
# Warning prefix names the public entry point called.
.HPB433_PREFIX_CIS <- "simultaneousCIs(): "
.HPB433_PREFIX_ES <- "eventStudy(): "

# Verify fixture regimes (dimensionality, `calc_ses`, non-degeneracy) up front.
test_that("the #433 fixtures really are high-dimensional and non-degenerate", {
	skip_on_cran()

	for (nm in c("hd_betwfe", "hd_fetwfe")) {
		fit <- .hpb433(nm)
		expect_true(fit$p >= fit$N * fit$T, info = nm)
		expect_true(fit$calc_ses, info = nm)
		expect_identical(fit$ci_type, "simultaneous", info = nm)
		# Non-degenerate so the empty-support early return does not pre-empt this site.
		expect_false(all(fit$catt_hats == 0), info = nm)
	}

	lo <- .hpb433("lo_betwfe")
	expect_true(lo$p < lo$N * lo$T)
	expect_true(lo$calc_ses)
	expect_identical(lo$ci_type, "simultaneous")

	dg <- .hpb433("degen_betwfe")
	expect_true(dg$p >= dg$N * dg$T)
	expect_true(all(dg$catt_hats == 0))
	expect_true(dg$calc_ses)
})

test_that("betwfe p >= NT warns on the analytic default, every family (#433)", {
	skip_on_cran()

	fit <- .hpb433("hd_betwfe")

	for (fam in c("event_study", "cohort", "all_post_treatment")) {
		ws <- testthat::capture_warnings(simultaneousCIs(fit, family = fam))
		expect_length(ws, 1L)
		expect_true(grepl(.HPB433_ANCHOR, ws, fixed = TRUE), info = fam)
		# Non-fetwfe has no high-dim bootstrap band; advise switching estimator.
		expect_true(grepl(.HPB433_REMEDY_OTHER, ws, fixed = TRUE), info = fam)
		expect_false(grepl(.HPB433_REMEDY_FETWFE, ws, fixed = TRUE), info = fam)
		expect_true(grepl(.HPB433_PREFIX_CIS, ws, fixed = TRUE), info = fam)
	}

	# Family-agnostic predicate also covers `family = "custom"`.
	ctr <- matrix(0, nrow = 1L, ncol = length(fit$treat_inds))
	ctr[1, 1] <- 1
	ws_custom <- testthat::capture_warnings(
		simultaneousCIs(fit, family = "custom", contrasts = ctr)
	)
	expect_length(ws_custom, 1L)
	expect_true(grepl(.HPB433_ANCHOR, ws_custom, fixed = TRUE))
})

test_that("fetwfe p >= NT warns on the analytic default, naming bootstrap (#433)", {
	skip_on_cran()

	fit <- .hpb433("hd_fetwfe")
	ws <- testthat::capture_warnings(simultaneousCIs(
		fit,
		family = "event_study"
	))

	expect_length(ws, 1L)
	expect_true(grepl(.HPB433_ANCHOR, ws, fixed = TRUE))
	expect_true(grepl(.HPB433_REMEDY_FETWFE, ws, fixed = TRUE))
	expect_false(grepl(.HPB433_REMEDY_OTHER, ws, fixed = TRUE))
})

# Positive carve-out: `fetwfe()` with `method = "bootstrap"` is uniformly valid.
test_that("fetwfe p >= NT under method = 'bootstrap' does NOT warn (#433)", {
	skip_on_cran()

	fit <- .hpb433("hd_fetwfe")
	ws <- testthat::capture_warnings(
		bo <- simultaneousCIs(
			fit,
			family = "event_study",
			method = "bootstrap",
			B = 200,
			seed = 1
		)
	)
	expect_length(ws, 0L)
	# Confirm it took the desparsified path rather than falling back.
	expect_identical(bo$regime, "high-dimensional")
})

test_that("betwfe p >= NT under method = 'bootstrap' still warns (#308 fold-in)", {
	skip_on_cran()

	fit <- .hpb433("hd_betwfe")
	ws <- testthat::capture_warnings(
		bo <- simultaneousCIs(
			fit,
			family = "event_study",
			method = "bootstrap",
			B = 200,
			seed = 1
		)
	)
	expect_length(ws, 1L)
	expect_true(grepl(.HPB433_ANCHOR, ws, fixed = TRUE))
	expect_true(grepl(.HPB433_REMEDY_OTHER, ws, fixed = TRUE))
	expect_identical(bo$regime, "fixed-p")
})

# Fit-time silence: verify the band was built and returned (`!is.null(band)`).
# On this fixture only one cohort has positive variance, so the cohort band
# takes the `sum(nondeg) <= 1` bypass (equal to pointwise bounds).
test_that("a fit-time simultaneous band on a p >= NT fit is silent (#433)", {
	skip_on_cran()

	# Separate unmemoized fit so `expect_no_warning()` wraps the fit call itself.
	expect_no_warning(fit <- betwfeWithSimulatedData(.hpb433("sim")))

	expect_true(fit$p >= fit$N * fit$T)
	expect_identical(fit$ci_type, "simultaneous")
	expect_true(all(!is.na(fit$catt_df$ci_low)))
	expect_true(all(!is.na(fit$catt_df$ci_high)))

	band <- fetwfe:::.apply_simultaneous_catt_band(
		fit,
		alpha = fit$alpha,
		has_valid_ses = TRUE
	)
	expect_false(is.null(band))
	expect_length(band$ci_low, nrow(fit$catt_df))
	# Row-order consistency check (weak here since bounds equal pointwise).
	expect_equal(fit$catt_df$ci_low, band$ci_low)
	expect_equal(fit$catt_df$ci_high, band$ci_high)
})

# Assert condition class as well as text (internal callers muffle by class).
test_that("eventStudy() on a p >= NT fit warns, as a classed condition (#433)", {
	skip_on_cran()

	for (nm in c("hd_betwfe", "hd_fetwfe")) {
		fit <- .hpb433(nm)

		ws <- testthat::capture_warnings(eventStudy(fit))
		expect_length(ws, 1L)
		expect_true(grepl(.HPB433_ANCHOR, ws, fixed = TRUE), info = nm)
		# Prefix names `eventStudy()`, not `simultaneousCIs()`.
		expect_true(grepl(.HPB433_PREFIX_ES, ws, fixed = TRUE), info = nm)
		expect_false(grepl(.HPB433_PREFIX_CIS, ws, fixed = TRUE), info = nm)

		cond <- tryCatch(eventStudy(fit), warning = function(w) w)
		expect_s3_class(cond, .HPB433_CLASS)
		expect_s3_class(cond, "warning")

		# Muffling returns the same data frame.
		expect_equal(
			fetwfe:::.event_study_quiet(fit),
			suppressWarnings(eventStudy(fit)),
			info = nm
		)
	}
})

test_that("print/summary/plot muffle the #433 condition while eventStudy warns", {
	skip_on_cran()

	fit <- .hpb433("hd_betwfe")

	# Non-vacuity: `eventStudy()` warns on this fit.
	expect_length(testthat::capture_warnings(eventStudy(fit)), 1L)

	expect_length(testthat::capture_warnings(capture.output(print(fit))), 0L)
	expect_length(testthat::capture_warnings(summary(fit)), 0L)
	expect_length(
		testthat::capture_warnings(capture.output(print(summary(fit)))),
		0L
	)
	skip_if_not_installed("ggplot2")
	expect_length(
		testthat::capture_warnings(
			ggplot2::ggplot_build(plot(fit, type = "event_study"))
		),
		0L
	)
})

test_that("a p < NT fit warns on neither route (#433)", {
	skip_on_cran()

	fit <- .hpb433("lo_betwfe")

	expect_length(
		testthat::capture_warnings(simultaneousCIs(
			fit,
			family = "event_study"
		)),
		0L
	)
	expect_length(
		testthat::capture_warnings(
			simultaneousCIs(
				fit,
				family = "event_study",
				method = "bootstrap",
				B = 200,
				seed = 1
			)
		),
		0L
	)
	expect_length(testthat::capture_warnings(eventStudy(fit)), 0L)
})

# Empty-support early return emits only the degenerate-support warning.
test_that("a degenerate p >= NT fit keeps only its #304 warning (#433)", {
	skip_on_cran()

	fit <- .hpb433("degen_betwfe")

	for (fam in c("cohort", "event_study")) {
		ws <- testthat::capture_warnings(simultaneousCIs(fit, family = fam))
		expect_length(ws, 1L)
		expect_true(
			grepl("bridge selection is NOT ", ws, fixed = TRUE),
			info = fam
		)
		expect_false(grepl(.HPB433_ANCHOR, ws, fixed = TRUE), info = fam)
	}
})

# Numeric pin on `event_study` (avoids the `sum(nondeg) <= 1` bypass that
# `cohort` hits on this fixture); tolerance 1e-8 for qmvnorm / Gram inversion.
test_that("the p >= NT band's numbers are pinned", {
	skip_on_cran()

	sc <- suppressWarnings(
		simultaneousCIs(.hpb433("hd_betwfe"), family = "event_study")
	)

	expect_identical(sc$K, 4L)
	expect_equal(
		sc$ci$estimate,
		c(-2.20745504378, 1.70151575038, 4.2711443154, 7.63427154249),
		tolerance = 1e-8
	)
	expect_equal(
		sc$ci$simultaneous_ci_low,
		c(-3.94196582441, -1.32612722398, 1.52481061594, 1.05461900892),
		tolerance = 1e-8
	)
	expect_equal(
		sc$ci$simultaneous_ci_high,
		c(-0.472944263157, 4.72915872475, 7.01747801487, 14.2139240761),
		tolerance = 1e-8
	)
	expect_equal(sc$critical_value, 2.44554997868, tolerance = 1e-8)
	# Non-vacuity: pin is a simultaneous quantity, not a disguised Wald interval.
	expect_gt(sc$critical_value, sc$pointwise_critical_value)
})

# Count occurrences (`sum(grepl())`) to catch double emission across previews.
test_that("print/summary render the #433 caveat exactly once (betwfe)", {
	skip_on_cran()

	fit <- .hpb433("hd_betwfe")

	out <- capture.output(print(fit))
	expect_equal(sum(grepl(.HPB433_NOTICE, out, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_OTHER, out, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_FETWFE, out, fixed = TRUE)), 0L)

	out_s <- capture.output(print(summary(fit)))
	expect_equal(sum(grepl(.HPB433_NOTICE, out_s, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_OTHER, out_s, fixed = TRUE)), 1L)

	# `highdim_band_notice` must survive `summary()`'s `keep` whitelist.
	s <- summary(fit)
	expect_true("highdim_band_notice" %in% names(s))
	expect_type(s$highdim_band_notice, "character")
})

test_that("print/summary render the #433 caveat exactly once (fetwfe)", {
	skip_on_cran()

	fit <- .hpb433("hd_fetwfe")

	out <- capture.output(print(fit))
	expect_equal(sum(grepl(.HPB433_NOTICE, out, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_FETWFE, out, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_OTHER, out, fixed = TRUE)), 0L)

	out_s <- capture.output(print(summary(fit)))
	expect_equal(sum(grepl(.HPB433_NOTICE, out_s, fixed = TRUE)), 1L)
	expect_equal(sum(grepl(.HPB433_REMEDY_FETWFE, out_s, fixed = TRUE)), 1L)
})

test_that("the #433 caveat does not render on p < NT", {
	skip_on_cran()

	lo <- .hpb433("lo_betwfe")
	expect_equal(
		sum(grepl("post-selection", capture.output(print(lo)), fixed = TRUE)),
		0L
	)
	expect_equal(
		sum(grepl(
			"post-selection",
			capture.output(print(summary(lo))),
			fixed = TRUE
		)),
		0L
	)
	expect_null(summary(lo)$highdim_band_notice)
})

test_that("the #433 caveat renders on p >= NT ci_type = 'pointwise' (#488)", {
	skip_on_cran()

	pw <- .hpb433("hd_betwfe_pointwise")
	expect_true(pw$p >= pw$N * pw$T)
	expect_identical(pw$ci_type, "pointwise")
	expect_false(isTRUE(pw$catt_band_applied))

	out <- capture.output(print(pw))
	expect_equal(
		sum(grepl("these are post-selection intervals", out, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.HPB433_REMEDY_OTHER, out, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.HPB433_NOTICE, out, fixed = TRUE)),
		0L
	)

	out_s <- capture.output(print(summary(pw)))
	expect_equal(
		sum(grepl("these are post-selection intervals", out_s, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.HPB433_REMEDY_OTHER, out_s, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.HPB433_NOTICE, out_s, fixed = TRUE)),
		0L
	)

	s_pw <- summary(pw)
	expect_type(s_pw$highdim_band_notice, "character")
	expect_match(
		s_pw$highdim_band_notice,
		"these are post-selection intervals",
		fixed = TRUE
	)
})

# Checks `isTRUE(calc_ses)` in the notice gate when bounds are all NA.
test_that("the #433 caveat does not render when calc_ses is FALSE", {
	skip_on_cran()

	fit <- .hpb433("gls_false_fetwfe")

	expect_true(fit$p >= fit$N * fit$T)
	expect_false(fit$calc_ses)
	expect_identical(fit$ci_type, "simultaneous")
	expect_true(all(is.na(fit$catt_df$ci_low)))

	expect_equal(
		sum(grepl("post-selection", capture.output(print(fit)), fixed = TRUE)),
		0L
	)
	expect_equal(
		sum(grepl(
			"post-selection",
			capture.output(print(summary(fit))),
			fixed = TRUE
		)),
		0L
	)
	expect_null(summary(fit)$highdim_band_notice)
})

# Degenerate `p >= N*T` fits still render the notice: at fit time the empty-support
# message is suppressed, so without the notice `print()` would show all-zero bounds
# under `[simultaneous 95% CI]` with no caveat.
test_that("the #433 caveat renders on a degenerate p >= NT fit (plan deviation)", {
	skip_on_cran()

	fit <- .hpb433("degen_betwfe")
	expect_true(all(fit$catt_hats == 0))

	expect_equal(
		sum(grepl(.HPB433_NOTICE, capture.output(print(fit)), fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(
			.HPB433_NOTICE,
			capture.output(print(summary(fit))),
			fixed = TRUE
		)),
		1L
	)
})

# Under `options(warn = 2)`, direct `eventStudy()` must error rather than
# silently falling through to pointwise bounds, while `.event_study_quiet()`'s
# class-keyed muffle keeps the simultaneous band. Call bare (wrapping in
# `suppressWarnings()` defeats `warn = 2` conversion).
test_that("options(warn = 2) does not silently downgrade the band (#433)", {
	skip_on_cran()

	fit <- .hpb433("hd_betwfe")
	ref <- fetwfe:::.event_study_quiet(fit)
	pw <- eventStudy(fit, ci_type = "pointwise")

	# Non-vacuity: bounds must differ so the check below detects a downgrade.
	expect_false(isTRUE(all.equal(ref$ci_low, pw$ci_low)))

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)

	err <- tryCatch(eventStudy(fit), error = function(e) e)
	expect_s3_class(err, "error")
	expect_true(grepl(.HPB433_ANCHOR, conditionMessage(err), fixed = TRUE))

	# Class-keyed muffle beats `warn = 2` and keeps the simultaneous band.
	q <- fetwfe:::.event_study_quiet(fit)
	expect_equal(q$ci_low, ref$ci_low)
	expect_equal(q$ci_high, ref$ci_high)
	expect_false(isTRUE(all.equal(q$ci_low, pw$ci_low)))

	# `print()` and `summary()` stay usable under `warn = 2`.
	expect_no_error(capture.output(print(fit)))
	expect_no_error(capture.output(print(summary(fit))))
})

# Type guards on `.highdim_postselection_band_notice()`: without them, e.g.
# `"356" >= 60 * 5` compares lexicographically and evaluates to TRUE.
test_that("the #433 notice helper rejects non-numeric dimensions", {
	nt <- fetwfe:::.highdim_postselection_band_notice

	# Positive controls: pin `band_applied = FALSE` (default), `TRUE`, and
	# `is_fetwfe = FALSE`.
	expect_match(
		nt(
			p = 356,
			N = 60,
			T_ = 5,
			calc_ses = TRUE,
			is_fetwfe = TRUE
		),
		"these are post-selection intervals",
		fixed = TRUE
	)

	expect_match(
		nt(
			p = 356,
			N = 60,
			T_ = 5,
			calc_ses = TRUE,
			is_fetwfe = TRUE,
			band_applied = TRUE
		),
		"this band is the post-selection fallback",
		fixed = TRUE
	)

	expect_match(
		nt(
			p = 356,
			N = 60,
			T_ = 5,
			calc_ses = TRUE,
			is_fetwfe = FALSE
		),
		.HPB433_REMEDY_OTHER,
		fixed = TRUE
	)

	for (bad in list("356", list(356), TRUE)) {
		expect_null(nt(
			p = bad,
			N = 60,
			T_ = 5,
			calc_ses = TRUE,
			is_fetwfe = TRUE
		))
	}
	expect_null(nt(
		p = 356,
		N = "60",
		T_ = 5,
		calc_ses = TRUE,
		is_fetwfe = TRUE
	))
	expect_null(nt(
		p = 356,
		N = 60,
		T_ = "5",
		calc_ses = TRUE,
		is_fetwfe = TRUE
	))

	expect_null(nt(NULL, 60, 5, TRUE, TRUE))
	expect_null(nt(NA_real_, 60, 5, TRUE, TRUE))
	expect_null(nt(356, 60, 5, FALSE, TRUE))
	expect_null(nt(299, 60, 5, TRUE, TRUE))
})
