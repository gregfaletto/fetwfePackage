# Tests for high-dimensional (`p >= N * T`) post-selection caveat captions in
# plot() (#461) and uniform caveat gating across `ci_type = "pointwise"` fits
# (#488).

.phc_cache <- new.env(parent = emptyenv())

.phc_build <- function(name) {
	switch(
		name,
		# High-dimensional fixture matching #433.
		sim433 = simulateData(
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
			seed = 1001
		),
		hd_bet_pw = betwfeWithSimulatedData(
			.phc("sim433"),
			ci_type = "pointwise"
		),
		hd_fet_pw = fetwfeWithSimulatedData(
			.phc("sim433"),
			ci_type = "pointwise"
		),
		hd_bet_deg = testthat::with_mocked_bindings(
			betwfeWithSimulatedData(.phc("sim433")),
			.apply_simultaneous_catt_band = function(...) NULL,
			.package = "fetwfe"
		),
		# Multi-cohort non-degenerate high-dimensional fixture.
		sim_mc = simulateData(
			genCoefs(
				G = 3,
				T = 5,
				d = 22,
				density = 0.25,
				eff_size = 6,
				seed = 11
			),
			N = 60,
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			seed = 1001
		),
		hd_bet_mc = betwfeWithSimulatedData(.phc("sim_mc")),
		hd_fet_mc = fetwfeWithSimulatedData(.phc("sim_mc")),
		hd_bet_mc_pw = betwfeWithSimulatedData(
			.phc("sim_mc"),
			ci_type = "pointwise"
		),
		hd_fet_mc_pw = fetwfeWithSimulatedData(
			.phc("sim_mc"),
			ci_type = "pointwise"
		),
		# Low-dimensional fixture (`p < N * T`).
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
		lo_fet = fetwfeWithSimulatedData(.phc("lo_sim")),
		lo_bet = betwfeWithSimulatedData(.phc("lo_sim")),
		lo_et = etwfeWithSimulatedData(.phc("lo_sim")),
		# High-dimensional degenerate-support fixture.
		degen_sim = simulateData(
			genCoefs(
				G = 4,
				T = 6,
				d = 12,
				density = 0.5,
				eff_size = 2,
				seed = 55
			),
			N = 30,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 55
		),
		degen_bet = betwfeWithSimulatedData(.phc("degen_sim"), q = 0.5),
		# High-dimensional `gls = FALSE` (`calc_ses = FALSE`) fixture.
		gls_false_fet = .phc_gls_false_fit(),
		stop("unknown fixture: ", name)
	)
}

.phc <- function(name) {
	if (!exists(name, envir = .phc_cache, inherits = FALSE)) {
		assign(name, .phc_build(name), envir = .phc_cache)
	}
	get(name, envir = .phc_cache, inherits = FALSE)
}

.phc_gls_false_fit <- function() {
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

.PHC_LINE1_BAND <- paste0(
	"Note: p >= N*T and this band is the post-selection fallback, ",
	"which under-covers."
)
.PHC_LINE1_INTERVALS <- paste0(
	"Note: p >= N*T and these are post-selection intervals, which ",
	"under-cover."
)
.PHC_REMEDY_FETWFE <- paste0(
	"Recompute with simultaneousCIs(fit, method = \"bootstrap\") for a ",
	"valid band."
)
.PHC_REMEDY_OTHER <- paste0(
	"No valid high-dimensional band exists for this estimator; use a ",
	"fetwfe() fit."
)

.expect_caption_lines <- function(p, line1, line2, info = NULL) {
	cap <- p$labels$caption
	expect_type(cap, "character")
	expect_length(cap, 1L)
	expect_false(endsWith(cap, "\n"), info = info)
	expect_false(grepl("\n  ", cap, fixed = TRUE), info = info)
	lines <- strsplit(cap, "\n", fixed = TRUE)[[1L]]
	expect_length(lines, 2L)
	expect_identical(lines[1L], line1, info = info)
	expect_identical(lines[2L], line2, info = info)
	expect_no_warning(ggplot2::ggplot_build(p))
}

.expect_no_caption <- function(p, info = NULL) {
	expect_null(p$labels$caption, info = info)
	expect_false("caption" %in% names(p$labels), info = info)
}

# ------------------------------------------------------------------------------
# Non-ggplot tests (execute even under `_R_CHECK_DEPENDS_ONLY_TESTS_=true`).
# ------------------------------------------------------------------------------

test_that("p >= NT ci_type = 'pointwise' matches degraded simultaneous caveat (#488)", {
	skip_on_cran()

	pw <- .phc("hd_bet_pw")
	deg <- .phc("hd_bet_deg")

	expect_true(pw$p >= pw$N * pw$T)
	expect_identical(pw$ci_type, "pointwise")
	expect_identical(deg$ci_type, "simultaneous")
	expect_false(pw$catt_band_applied)
	expect_false(deg$catt_band_applied)

	expect_equal(pw$catt_df$ci_low, deg$catt_df$ci_low, tolerance = 1e-10)
	expect_equal(pw$catt_df$ci_high, deg$catt_df$ci_high, tolerance = 1e-10)

	s_pw <- summary(pw)
	s_deg <- summary(deg)
	expect_type(s_pw$highdim_band_notice, "character")
	expect_identical(s_pw$highdim_band_notice, s_deg$highdim_band_notice)

	out_pw <- capture.output(print(pw))
	out_deg <- capture.output(print(deg))
	expect_equal(
		sum(grepl(.PHC_LINE1_INTERVALS, out_pw, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.PHC_REMEDY_OTHER, out_pw, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.PHC_LINE1_BAND, out_pw, fixed = TRUE)),
		0L
	)
	expect_identical(
		grep("Note: p >= N*T", out_pw, fixed = TRUE, value = TRUE),
		grep("Note: p >= N*T", out_deg, fixed = TRUE, value = TRUE)
	)
	expect_identical(
		grep(.PHC_REMEDY_OTHER, out_pw, fixed = TRUE, value = TRUE),
		grep(.PHC_REMEDY_OTHER, out_deg, fixed = TRUE, value = TRUE)
	)

	# fetwfe ci_type = "pointwise" uses the fetwfe bootstrap remedy.
	fet_pw <- .phc("hd_fet_pw")
	expect_true(fet_pw$p >= fet_pw$N * fet_pw$T)
	expect_identical(fet_pw$ci_type, "pointwise")
	out_fet_pw <- capture.output(print(fet_pw))
	expect_equal(
		sum(grepl(.PHC_LINE1_INTERVALS, out_fet_pw, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.PHC_REMEDY_FETWFE, out_fet_pw, fixed = TRUE)),
		1L
	)
	expect_equal(
		sum(grepl(.PHC_REMEDY_OTHER, out_fet_pw, fixed = TRUE)),
		0L
	)
})

test_that(".highdim_plot_caption() formats exact two-line captions and respects gates (#461, #488)", {
	skip_on_cran()

	fn <- fetwfe:::.highdim_plot_caption
	hd_fet <- .phc("hd_fet_mc")
	hd_bet <- .phc("hd_bet_mc")
	lo_bet <- .phc("lo_bet")
	gls_false <- .phc("gls_false_fet")

	cases <- list(
		list(
			fit = hd_fet,
			band_applied = TRUE,
			line1 = .PHC_LINE1_BAND,
			line2 = .PHC_REMEDY_FETWFE,
			label = "fetwfe / band_applied = TRUE"
		),
		list(
			fit = hd_fet,
			band_applied = FALSE,
			line1 = .PHC_LINE1_INTERVALS,
			line2 = .PHC_REMEDY_FETWFE,
			label = "fetwfe / band_applied = FALSE"
		),
		list(
			fit = hd_bet,
			band_applied = TRUE,
			line1 = .PHC_LINE1_BAND,
			line2 = .PHC_REMEDY_OTHER,
			label = "betwfe / band_applied = TRUE"
		),
		list(
			fit = hd_bet,
			band_applied = FALSE,
			line1 = .PHC_LINE1_INTERVALS,
			line2 = .PHC_REMEDY_OTHER,
			label = "betwfe / band_applied = FALSE"
		)
	)

	for (cs in cases) {
		cap <- fn(cs$fit, band_applied = cs$band_applied)
		expect_type(cap, "character")
		expect_length(cap, 1L)
		expect_false(endsWith(cap, "\n"), info = cs$label)
		expect_false(grepl("\n  ", cap, fixed = TRUE), info = cs$label)
		lines <- strsplit(cap, "\n", fixed = TRUE)[[1L]]
		expect_length(lines, 2L)
		expect_identical(lines[1L], cs$line1, info = cs$label)
		expect_identical(lines[2L], cs$line2, info = cs$label)
	}

	expect_null(fn(lo_bet, band_applied = TRUE))
	expect_null(fn(lo_bet, band_applied = FALSE))
	expect_null(fn(gls_false, band_applied = TRUE))
	expect_null(fn(gls_false, band_applied = FALSE))
})

# ------------------------------------------------------------------------------
# Plot tests (require Suggested `ggplot2`).
# ------------------------------------------------------------------------------

test_that("multi-cohort high-dim fixture has non-degenerate simultaneous CATT bands (#461)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	for (nm in c("hd_fet_mc", "hd_bet_mc")) {
		fit <- .phc(nm)
		expect_true(fit$p >= fit$N * fit$T, info = nm)
		expect_true(fit$internal$calc_ses, info = nm)
		expect_true(fit$catt_band_applied, info = nm)
		se <- fit$catt_df$se
		expect_gte(sum(is.finite(se) & se > 0), 2L)
		z <- stats::qnorm(1 - fit$alpha / 2)
		pw_width <- 2 * z * se
		sim_width <- fit$catt_df$ci_high - fit$catt_df$ci_low
		expect_gt(max(abs(sim_width - pw_width)), 1e-4)
	}
})

test_that("plot() attaches the high-dim caveat caption on fetwfe and betwfe fits (#461, #488)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	specs <- list(
		list(
			fit = .phc("hd_fet_mc"),
			remedy = .PHC_REMEDY_FETWFE,
			nm = "fetwfe"
		),
		list(fit = .phc("hd_bet_mc"), remedy = .PHC_REMEDY_OTHER, nm = "betwfe")
	)

	for (sp in specs) {
		expect_no_warning(p_es <- plot(sp$fit, type = "event_study"))
		.expect_caption_lines(
			p_es,
			.PHC_LINE1_BAND,
			sp$remedy,
			info = paste(sp$nm, "event_study")
		)

		expect_no_warning(p_catt <- plot(sp$fit, type = "catt"))
		.expect_caption_lines(
			p_catt,
			.PHC_LINE1_BAND,
			sp$remedy,
			info = paste(sp$nm, "catt")
		)

		# Explicit alpha on catt recomputes pointwise Wald intervals.
		expect_no_warning(p_catt_a <- plot(sp$fit, type = "catt", alpha = 0.1))
		.expect_caption_lines(
			p_catt_a,
			.PHC_LINE1_INTERVALS,
			sp$remedy,
			info = paste(sp$nm, "catt alpha = 0.1")
		)

		# Explicit alpha on event_study re-runs the simultaneous fallback band.
		expect_no_warning(
			p_es_a <- plot(sp$fit, type = "event_study", alpha = 0.1)
		)
		.expect_caption_lines(
			p_es_a,
			.PHC_LINE1_BAND,
			sp$remedy,
			info = paste(sp$nm, "event_study alpha = 0.1")
		)

		# conf_int = FALSE draws no intervals and omits the caption.
		expect_no_warning(
			p_es_noci <- plot(sp$fit, type = "event_study", conf_int = FALSE)
		)
		.expect_no_caption(
			p_es_noci,
			info = paste(sp$nm, "event_study conf_int = FALSE")
		)

		expect_no_warning(
			p_catt_noci <- plot(sp$fit, type = "catt", conf_int = FALSE)
		)
		.expect_no_caption(
			p_catt_noci,
			info = paste(sp$nm, "catt conf_int = FALSE")
		)
	}
})

test_that("plot(type = 'event_study') stays usable under options(warn = 2) with simultaneous bounds (#461)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	fit <- .phc("hd_bet_mc")
	ref_es <- fetwfe:::.event_study_quiet(fit)
	pw_es <- eventStudy(fit, ci_type = "pointwise")
	expect_false(isTRUE(all.equal(ref_es$ci_low, pw_es$ci_low)))

	old <- options(warn = 2)
	on.exit(options(old), add = TRUE)

	p <- plot(fit, type = "event_study")
	.expect_caption_lines(p, .PHC_LINE1_BAND, .PHC_REMEDY_OTHER)
	expect_equal(p$data$ci_low, ref_es$ci_low)
	expect_equal(p$data$ci_high, ref_es$ci_high)
	expect_false(isTRUE(all.equal(p$data$ci_low, pw_es$ci_low)))
})

test_that("plot() on p >= NT ci_type = 'pointwise' fits uses post-selection intervals wording (#461, #488)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	specs <- list(
		list(
			fit = .phc("hd_bet_mc_pw"),
			remedy = .PHC_REMEDY_OTHER,
			nm = "betwfe pw"
		),
		list(
			fit = .phc("hd_fet_mc_pw"),
			remedy = .PHC_REMEDY_FETWFE,
			nm = "fetwfe pw"
		)
	)

	for (sp in specs) {
		expect_identical(sp$fit$ci_type, "pointwise", info = sp$nm)

		expect_no_warning(p_es <- plot(sp$fit, type = "event_study"))
		.expect_caption_lines(
			p_es,
			.PHC_LINE1_INTERVALS,
			sp$remedy,
			info = paste(sp$nm, "event_study")
		)

		expect_no_warning(p_catt <- plot(sp$fit, type = "catt"))
		.expect_caption_lines(
			p_catt,
			.PHC_LINE1_INTERVALS,
			sp$remedy,
			info = paste(sp$nm, "catt")
		)

		.expect_no_caption(
			plot(sp$fit, type = "event_study", conf_int = FALSE),
			info = paste(sp$nm, "event_study conf_int = FALSE")
		)
		.expect_no_caption(
			plot(sp$fit, type = "catt", conf_int = FALSE),
			info = paste(sp$nm, "catt conf_int = FALSE")
		)
	}
})

test_that("plot() keys caption wording on each view's own band_applied status (#461, #488)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	# Direction 1: catt_band_applied = FALSE, event_study band_applied = TRUE.
	deg <- .phc("hd_bet_deg")
	pw <- .phc("hd_bet_pw")
	expect_false(deg$catt_band_applied)
	expect_true(isTRUE(attr(fetwfe:::.event_study_quiet(deg), "band_applied")))

	p_deg_catt <- plot(deg, type = "catt")
	p_pw_catt <- plot(pw, type = "catt")
	expect_identical(p_deg_catt$labels$caption, p_pw_catt$labels$caption)
	.expect_caption_lines(p_deg_catt, .PHC_LINE1_INTERVALS, .PHC_REMEDY_OTHER)

	p_deg_es <- plot(deg, type = "event_study")
	.expect_caption_lines(p_deg_es, .PHC_LINE1_BAND, .PHC_REMEDY_OTHER)

	# Direction 2: catt_band_applied = TRUE, event_study band_applied = FALSE
	# with finite pointwise event-study bounds.
	hd_bet <- .phc("hd_bet_mc")
	expect_true(hd_bet$catt_band_applied)
	p_mock_es <- testthat::with_mocked_bindings(
		plot(hd_bet, type = "event_study"),
		.event_study_simultaneous_bounds = function(...) NULL,
		.package = "fetwfe"
	)
	.expect_caption_lines(p_mock_es, .PHC_LINE1_INTERVALS, .PHC_REMEDY_OTHER)
	.expect_caption_lines(
		plot(hd_bet, type = "catt"),
		.PHC_LINE1_BAND,
		.PHC_REMEDY_OTHER
	)

	# Degenerate all-zero-support fit: catt_df has finite [0, 0] bounds under
	# catt_band_applied = TRUE (shows fallback caption), while eventStudy()
	# returns all-NA bounds (no error bars drawn, so caption is omitted).
	dg <- .phc("degen_bet")
	es_dg <- fetwfe:::.event_study_quiet(dg)
	expect_true(dg$p >= dg$N * dg$T)
	expect_true(isTRUE(dg$internal$calc_ses))
	expect_true(dg$catt_band_applied)
	expect_true(all(
		is.finite(dg$catt_df$ci_low) & is.finite(dg$catt_df$ci_high)
	))
	expect_true(all(is.na(es_dg$ci_low)) && all(is.na(es_dg$ci_high)))

	.expect_no_caption(plot(dg, type = "event_study"), info = "degen es all-NA")
	.expect_caption_lines(
		plot(dg, type = "catt"),
		.PHC_LINE1_BAND,
		.PHC_REMEDY_OTHER
	)

	# Singular selected-support Gram fallback in eventStudy() also yields all-NA
	# bounds on a calc_ses = TRUE high-dim fit and omits the caption.
	p_sing_es <- testthat::with_mocked_bindings(
		plot(hd_bet, type = "event_study"),
		.recompute_gram_and_sandwich = function(...) {
			list(
				gram_inv = NULL,
				calc_ses = FALSE,
				sandwich_full = NULL,
				treat_block_mask = NULL
			)
		},
		.package = "fetwfe"
	)
	.expect_no_caption(p_sing_es, info = "singular Gram es all-NA")

	# All-NA catt_df bounds on a calc_ses = TRUE high-dim fit also omit the
	# caption in plot(type = "catt") (both default and explicit alpha).
	na_catt <- hd_bet
	na_catt$catt_df$se[] <- NA_real_
	na_catt$catt_df$ci_low[] <- NA_real_
	na_catt$catt_df$ci_high[] <- NA_real_
	.expect_no_caption(plot(na_catt, type = "catt"), info = "catt all-NA")
	.expect_no_caption(
		plot(na_catt, type = "catt", alpha = 0.1),
		info = "catt all-NA explicit alpha"
	)

	# Partial-NA views (at least one finite interval drawn) still show the
	# caption in both plot(type = "catt") and plot(type = "event_study").
	part_catt <- hd_bet
	part_catt$catt_df$se[-1L] <- NA_real_
	part_catt$catt_df$ci_low[-1L] <- NA_real_
	part_catt$catt_df$ci_high[-1L] <- NA_real_
	.expect_caption_lines(
		plot(part_catt, type = "catt"),
		.PHC_LINE1_BAND,
		.PHC_REMEDY_OTHER,
		info = "catt partial-NA"
	)
	.expect_caption_lines(
		plot(part_catt, type = "catt", alpha = 0.1),
		.PHC_LINE1_INTERVALS,
		.PHC_REMEDY_OTHER,
		info = "catt partial-NA explicit alpha"
	)

	es_part <- fetwfe:::.event_study_quiet(hd_bet)
	es_part$se[-1L] <- NA_real_
	es_part$ci_low[-1L] <- NA_real_
	es_part$ci_high[-1L] <- NA_real_
	p_part_es <- testthat::with_mocked_bindings(
		plot(hd_bet, type = "event_study"),
		.event_study_quiet = function(...) es_part,
		.package = "fetwfe"
	)
	.expect_caption_lines(
		p_part_es,
		.PHC_LINE1_BAND,
		.PHC_REMEDY_OTHER,
		info = "es partial-NA"
	)
})

test_that("plot() omits the high-dim caption on p < NT and calc_ses = FALSE fits (#461)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	for (nm in c("lo_fet", "lo_bet", "lo_et")) {
		fit <- .phc(nm)
		expect_true(fit$p < fit$N * fit$T, info = nm)
		.expect_no_caption(
			plot(fit, type = "event_study"),
			info = paste(nm, "es")
		)
		.expect_no_caption(plot(fit, type = "catt"), info = paste(nm, "catt"))
	}

	gls_false <- .phc("gls_false_fet")
	expect_true(gls_false$p >= gls_false$N * gls_false$T)
	expect_false(gls_false$internal$calc_ses)
	.expect_no_caption(
		plot(gls_false, type = "event_study"),
		info = "gls=FALSE es"
	)
	.expect_no_caption(plot(gls_false, type = "catt"), info = "gls=FALSE catt")
})

test_that("plot.fetwfe_etwfe() routes through the shared high-dim caption path (#461, #488)", {
	skip_if_not_installed("ggplot2")
	skip_on_cran()

	et <- .phc("lo_et")
	et$p <- et$N * et$T
	et$beta_hat <- c(et$beta_hat, rep(0, et$p - length(et$beta_hat)))

	expect_no_warning(p_catt_band <- plot(et, type = "catt"))
	.expect_caption_lines(p_catt_band, .PHC_LINE1_BAND, .PHC_REMEDY_OTHER)

	expect_no_warning(p_catt_a <- plot(et, type = "catt", alpha = 0.1))
	.expect_caption_lines(p_catt_a, .PHC_LINE1_INTERVALS, .PHC_REMEDY_OTHER)

	et_no_band <- et
	et_no_band$catt_band_applied <- FALSE
	expect_no_warning(p_catt_nb <- plot(et_no_band, type = "catt"))
	.expect_caption_lines(p_catt_nb, .PHC_LINE1_INTERVALS, .PHC_REMEDY_OTHER)

	expect_no_warning(p_es <- plot(et, type = "event_study"))
	.expect_caption_lines(p_es, .PHC_LINE1_BAND, .PHC_REMEDY_OTHER)

	.expect_no_caption(plot(et, type = "catt", conf_int = FALSE))
	.expect_no_caption(plot(et, type = "event_study", conf_int = FALSE))
})
