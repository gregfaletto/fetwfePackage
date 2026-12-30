# print.simultaneous_cis() / print.debiased_att() high-dimensional diagnostics
# and back-compat "debiased_att" class + tidy() schema. Output is checked by
# substring (not snapshot) because diagnostics include seed-dependent numbers.

skip_if_not_installed("lme4")
.fp_fit_326 <- local({
	cf <- genCoefs(G = 3, T = 5, d = 2, density = 0.5, eff_size = 2, seed = 1)
	sim <- simulateData(
		cf,
		N = 120,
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

.hd_fit_326_cache <- new.env(parent = emptyenv())
.get_hd_fit_326 <- function() {
	if (!exists("fit", envir = .hd_fit_326_cache, inherits = FALSE)) {
		fit <- fetwfe:::.with_preserved_rng(5L, {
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
		assign("fit", fit, envir = .hd_fit_326_cache)
	}
	get("fit", envir = .hd_fit_326_cache, inherits = FALSE)
}

test_that("debiasedATT() returns a classed, back-compat 'debiased_att' object (#326)", {
	db <- debiasedATT(.fp_fit_326)
	expect_s3_class(db, "debiased_att")
	expect_identical(
		names(db),
		c(
			"att",
			"se",
			"ci_low",
			"ci_high",
			"var_reg",
			"var_weight",
			"var_means"
		)
	)
	expect_true(all(vapply(
		db,
		function(z) is.numeric(z) && length(z) == 1L,
		NA
	)))
	td <- tidy(db)
	expect_s3_class(td, "data.frame")
	expect_identical(
		names(td),
		c("term", "estimate", "std.error", "conf.low", "conf.high")
	)
	expect_equal(td$estimate, db$att)
	expect_equal(td$conf.low, db$ci_low)
})

test_that("print.debiased_att shows the high-dim diagnostics only in the high-dim regime (#326)", {
	out_fp <- capture.output(print(debiasedATT(.fp_fit_326)))
	expect_true(any(grepl("Debiased overall ATT \\(fixed-p regime\\)", out_fp)))
	expect_true(any(grepl("Estimate:", out_fp)))
	expect_false(any(grepl("EXPERIMENTAL|nodewise", out_fp)))

	skip_on_cran()
	db_hd <- suppressWarnings(debiasedATT(.get_hd_fit_326(), lambda_c = "cv"))
	expect_s3_class(db_hd, "debiased_att")
	out_hd <- capture.output(print(db_hd))
	expect_true(any(grepl("high-dimensional regime", out_hd)))
	expect_false(any(grepl("EXPERIMENTAL", out_hd)))
	expect_true(any(grepl(
		"overall-ATT coverage near nominal in simulations whose effects do",
		out_hd,
		fixed = TRUE
	)))
	expect_false(any(grepl("debiased.highdim", out_hd, fixed = TRUE)))
	expect_false(any(grepl("Theorem|Faletto|revised manuscript", out_hd)))
	expect_true(any(grepl("nodewise penalty: lambda_c", out_hd)))
	expect_true(any(grepl("converged.*KKT-feasible", out_hd)))

	td_hd <- tidy(db_hd)
	expect_s3_class(td_hd, "data.frame")
	expect_equal(nrow(td_hd), 1L)
	expect_named(
		td_hd,
		c("term", "estimate", "std.error", "conf.low", "conf.high")
	)
})

test_that("print.simultaneous_cis shows the high-dim diagnostics block only in the high-dim regime (#326)", {
	out_fp <- capture.output(print(simultaneousCIs(
		.fp_fit_326,
		family = "cohort"
	)))
	expect_false(any(grepl("EXPERIMENTAL|nodewise penalty", out_fp)))

	skip_on_cran()
	sc_hd <- suppressWarnings(simultaneousCIs(
		.get_hd_fit_326(),
		family = "cohort",
		method = "bootstrap",
		B = 200,
		seed = 1,
		lambda_c = "cv"
	))
	expect_identical(sc_hd$regime, "high-dimensional")
	out_hd <- capture.output(print(sc_hd))
	expect_true(any(grepl(
		"High-dimensional \\(p >= NT\\) desparsified band",
		out_hd
	)))
	expect_false(any(grepl("EXPERIMENTAL", out_hd)))
	expect_true(any(grepl("family-wise coverage near nominal", out_hd)))
	expect_true(any(grepl(
		"effects do not vary with the covariates; diagnostics below]",
		out_hd,
		fixed = TRUE
	)))
	expect_false(any(grepl("debiased.highdim", out_hd, fixed = TRUE)))
	expect_false(any(grepl("Theorem|Faletto|revised manuscript", out_hd)))
	expect_true(any(grepl(
		"nodewise directions:.*converged.*KKT-feasible",
		out_hd
	)))
	expect_true(any(grepl("simultaneous_ci_low", out_hd)))
})

test_that("the high-dim event_study propensity-channel feasibility count uses the gate's slack (#326)", {
	skip_on_cran()
	# Nodewise solver binds the constraint with tiny round-off overshoot; without
	# .riesz_feasible()'s slack, strict <= collapses the KKT-feasible count to 0.
	sc_es <- suppressWarnings(simultaneousCIs(
		.get_hd_fit_326(),
		family = "event_study",
		method = "bootstrap",
		B = 200,
		seed = 1,
		lambda_c = "cv"
	))
	expect_identical(sc_es$regime, "high-dimensional")
	expect_false(is.null(sc_es$propensity_feasibility)) # the channel exists here
	out_es <- capture.output(print(sc_es))
	prop_line <- grep("propensity channel", out_es, value = TRUE)
	expect_length(prop_line, 1L)
	feas <- as.integer(sub(
		".*converged, ([0-9]+)/[0-9]+ KKT-feasible.*",
		"\\1",
		prop_line
	))
	expect_gt(feas, 0L)
})
