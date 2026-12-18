# 2x2 (T = 2, G = 1) and late-adopting single-treatment-effect (num_treats = 1)
# support. fetwfe() warns "no fusion" only at T = 2 (late-adopting T >= 3 still
# fuses time FEs; betwfe/etwfe/twfeCovs do not fuse).

# Hand-built single-cohort panel adopting at `adopt` with additive effect `tau`.
.s251_make_panel <- function(
	N = 240,
	T = 6,
	adopt = 2,
	tau = 2,
	frac = 0.5,
	seed = 251
) {
	set.seed(seed)
	units <- sprintf("u%03d", seq_len(N))
	treated_units <- units[seq_len(round(N * frac))]
	rows <- do.call(
		rbind,
		lapply(units, function(u) {
			is_tr <- u %in% treated_units
			unit_effect <- rnorm(1)
			time_shocks <- rnorm(T)
			cov1 <- rnorm(T)
			cov2 <- stats::runif(T)
			treat <- as.integer(is_tr & (seq_len(T) >= adopt))
			y <- unit_effect +
				time_shocks +
				0.5 * cov1 +
				tau * treat +
				rnorm(T, sd = 0.3)
			data.frame(
				time = as.integer(seq_len(T)),
				unit = as.character(u),
				treatment = treat,
				cov1 = cov1,
				cov2 = cov2,
				y = y
			)
		})
	)
	rows[order(rows$unit, rows$time), , drop = FALSE]
}

.s251_fit <- function(pdata, estimator = fetwfe, ...) {
	estimator(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE,
		...
	)
}

test_that("all four estimators fit a 2x2 (T = 2, G = 1) panel", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	p22 <- .s251_make_panel(N = 240, T = 2, adopt = 2, tau = 2, seed = 2202)

	res_f <- suppressWarnings(.s251_fit(p22, fetwfe))
	expect_s3_class(res_f, "fetwfe")
	expect_equal(res_f$G, 1)
	expect_equal(res_f$T, 2)
	expect_equal(nrow(res_f$catt_df), 1L)
	expect_true(is.finite(res_f$att_hat))
	expect_true(is.finite(res_f$att_se))
	expect_gt(res_f$att_se, 0)
	expect_equal(res_f$att_hat, 2, tolerance = 0.3)

	res_e <- .s251_fit(p22, etwfe)
	expect_s3_class(res_e, "fetwfe_etwfe")
	expect_equal(res_e$T, 2)
	expect_equal(res_e$att_hat, 2, tolerance = 0.3)

	res_b <- .s251_fit(p22, betwfe)
	expect_s3_class(res_b, "betwfe")
	expect_equal(res_b$T, 2)
	expect_equal(res_b$att_hat, 2, tolerance = 0.3)

	res_t <- .s251_fit(p22, twfeCovs)
	expect_s3_class(res_t, "twfeCovs")
	expect_equal(res_t$T, 2)
	expect_true(is.finite(res_t$att_hat))
	expect_true(is.finite(res_t$att_se))
	# On a clean 2x2 with one cohort, twfeCovs also recovers tau = 2.
	expect_equal(res_t$att_hat, 2, tolerance = 0.3)
})

test_that("fetwfe add_ridge fits a 2x2 panel (the relaxed T >= 2L fusion guard)", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	p22 <- .s251_make_panel(N = 240, T = 2, adopt = 2, tau = 2, seed = 2203)
	res <- suppressWarnings(.s251_fit(p22, fetwfe, add_ridge = TRUE))
	expect_s3_class(res, "fetwfe")
	expect_equal(res$T, 2)
	expect_true(is.finite(res$att_hat))
	expect_equal(res$att_hat, 2, tolerance = 0.3)
})

test_that("accessors and SE paths work at T = 2", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	p22 <- .s251_make_panel(N = 240, T = 2, adopt = 2, tau = 2, seed = 2204)
	res <- suppressWarnings(.s251_fit(p22, fetwfe))

	es <- eventStudy(res)
	expect_s3_class(es, "eventStudy")
	expect_equal(nrow(es), 1L)
	expect_true(all(es$n_cohorts == 1L))
	expect_true(all(is.finite(es$estimate)))

	cs <- cohortStudy(res)
	expect_s3_class(cs, "cohortStudy")
	expect_equal(nrow(cs), 1L)

	sci_cohort <- simultaneousCIs(res, family = "cohort")
	expect_s3_class(sci_cohort, "simultaneous_cis")
	expect_equal(sci_cohort$K, 1L)

	sci_es <- simultaneousCIs(res, family = "event_study")
	expect_s3_class(sci_es, "simultaneous_cis")
	expect_equal(nrow(sci_es$ci), 1L)
	expect_true(all(is.finite(sci_es$ci$simultaneous_ci_low)))
	expect_true(all(is.finite(sci_es$ci$simultaneous_ci_high)))

	sci_all <- simultaneousCIs(res, family = "all_post_treatment")
	expect_s3_class(sci_all, "simultaneous_cis")

	res_cons <- suppressWarnings(.s251_fit(
		p22,
		fetwfe,
		se_type = "conservative"
	))
	expect_true(is.finite(res_cons$att_se))
	expect_gt(res_cons$att_se, 0)

	res_clus <- suppressWarnings(.s251_fit(p22, fetwfe, se_type = "cluster"))
	expect_true(is.finite(res_clus$att_se))
	expect_gt(res_clus$att_se, 0)
})

test_that("all four estimators fit a late-adopting (G = 1, T = 5) num_treats = 1 panel", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	plate <- .s251_make_panel(N = 240, T = 5, adopt = 5, tau = 2, seed = 2205)

	res_f <- .s251_fit(plate, fetwfe)
	expect_s3_class(res_f, "fetwfe")
	expect_equal(res_f$G, 1)
	expect_equal(res_f$T, 5)
	expect_equal(nrow(res_f$catt_df), 1L)
	expect_true(is.finite(res_f$att_hat))
	expect_true(is.finite(res_f$att_se))
	expect_gt(res_f$att_se, 0)
	expect_equal(res_f$att_hat, 2, tolerance = 0.4)

	res_e <- .s251_fit(plate, etwfe)
	expect_s3_class(res_e, "fetwfe_etwfe")
	expect_equal(res_e$att_hat, 2, tolerance = 0.4)

	res_b <- .s251_fit(plate, betwfe)
	expect_s3_class(res_b, "betwfe")
	expect_equal(res_b$att_hat, 2, tolerance = 0.4)

	res_t <- .s251_fit(plate, twfeCovs)
	expect_s3_class(res_t, "twfeCovs")
	expect_true(is.finite(res_t$att_hat))
	expect_equal(res_t$att_hat, 2, tolerance = 0.4)
})

test_that("fetwfe() warns about no fusion at T = 2", {
	skip_if_not_installed("lme4")
	p22 <- .s251_make_panel(N = 120, T = 2, adopt = 2, tau = 0, seed = 2210)
	expect_warning(
		.s251_fit(p22, fetwfe),
		"no fusion",
		ignore.case = TRUE
	)
})

test_that("fetwfe() does NOT warn at a late-adopting num_treats = 1 case (T >= 3)", {
	skip_if_not_installed("lme4")
	# T = 5 still fuses T - 1 = 4 time FEs, so no warning fires.
	plate <- .s251_make_panel(N = 120, T = 5, adopt = 5, tau = 0, seed = 2211)
	expect_warning(.s251_fit(plate, fetwfe), NA)
})

test_that("fetwfe() does NOT warn at num_treats >= 2", {
	skip_if_not_installed("lme4")
	pmulti <- .s251_make_panel(N = 120, T = 6, adopt = 2, tau = 0, seed = 2212)
	expect_warning(.s251_fit(pmulti, fetwfe), NA)
})

test_that("betwfe() and etwfe() do NOT warn at T = 2", {
	skip_if_not_installed("lme4")
	p22 <- .s251_make_panel(N = 120, T = 2, adopt = 2, tau = 0, seed = 2213)
	expect_warning(.s251_fit(p22, betwfe), NA)
	expect_warning(.s251_fit(p22, etwfe), NA)
	expect_warning(.s251_fit(p22, twfeCovs), NA)
})

test_that("fetwfe() runs across a T = 2..6 sweep, warning only at T = 2", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	for (Tval in 2:6) {
		pdata <- .s251_make_panel(
			N = 160,
			T = Tval,
			adopt = 2,
			tau = 1,
			seed = 2220 + Tval
		)
		warned <- FALSE
		res <- withCallingHandlers(
			.s251_fit(pdata, fetwfe),
			warning = function(cnd) {
				if (
					grepl(
						"no fusion",
						conditionMessage(cnd),
						ignore.case = TRUE
					)
				) {
					warned <<- TRUE
				}
				invokeRestart("muffleWarning")
			}
		)
		expect_s3_class(res, "fetwfe")
		expect_equal(res$T, Tval)
		expect_true(is.finite(res$att_hat))
		expect_equal(warned, Tval == 2L)
	}
})

test_that("genCoefs and simulateData round-trip at T = 2", {
	skip_if_not_installed("lme4")
	# seed = 251 yields a non-zero effect (density must stay strictly in (0, 1)).
	coefs <- genCoefs(
		G = 1,
		T = 2,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 251
	)
	expect_s3_class(coefs, "FETWFE_coefs")
	expect_equal(coefs$G, 1)
	expect_equal(coefs$T, 2)

	tes <- getTes(coefs)
	expect_length(tes$actual_cohort_tes, 1L)
	expect_equal(tes$att_true, tes$actual_cohort_tes[1])

	sim <- simulateData(
		coefs,
		N = 400,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 251
	)
	expect_equal(sim$G, 1)
	expect_equal(sim$T, 2)
	expect_s3_class(sim$pdata, "data.frame")
	treated <- sim$pdata[sim$pdata$treatment == 1L, , drop = FALSE]
	first_treat <- stats::aggregate(time ~ unit, data = treated, FUN = min)
	expect_equal(length(unique(first_treat$time)), 1L)

	fit <- suppressWarnings(fetwfe(
		pdata = sim$pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = sim$covs,
		response = "y",
		verbose = FALSE
	))
	expect_equal(fit$T, 2)
	expect_true(is.finite(fit$att_hat))
	expect_equal(fit$att_hat, tes$att_true, tolerance = 0.4)
})
