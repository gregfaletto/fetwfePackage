# High-dimensional (p >= NT) fixture: G = 3, T = 5, d = 22, N = 40 gives
# p = 390 >= NT = 200. sig_eps_sq and sig_eps_c_sq must be supplied because
# REML cannot estimate them when p >= N(T - 1).
.hd_fit_328 <- function(q) {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = q,
		verbose = FALSE,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5
	)
}

# High-dim debiasedATT() refits its own q = 1 nuisance, so `att` and `var_reg`
# are q-invariant while `var_weight` (and thus `se`) varies with q.
test_that("high-dim debiasedATT() accepts q in {0.25,0.5,1} and the point estimate is q-invariant (#328)", {
	skip_on_cran()
	f025 <- .hd_fit_328(0.25)
	f05 <- .hd_fit_328(0.5)
	expect_gte(ncol(f05$internal$X_final), nrow(f05$internal$X_final))
	f1 <- .hd_fit_328(1)

	# Non-vacuity: bridge fits differ across q.
	expect_false(isTRUE(all.equal(f05$att_hat, f1$att_hat)))
	expect_false(isTRUE(all.equal(f05$att_hat, f025$att_hat)))

	d025 <- debiasedATT(f025)
	d05 <- debiasedATT(f05)
	d1 <- debiasedATT(f1)

	for (d in list(d025, d05, d1)) {
		expect_s3_class(d, "debiased_att")
		expect_true(is.finite(d$att) && is.finite(d$se) && d$se > 0)
		expect_false(is.null(d$lambda_node))
	}

	expect_equal(d1$att, d05$att, tolerance = 1e-9)
	expect_equal(d025$att, d05$att, tolerance = 1e-9)
	expect_equal(d1$var_reg, d05$var_reg, tolerance = 1e-9)
	expect_equal(d025$var_reg, d05$var_reg, tolerance = 1e-9)
	expect_false(isTRUE(all.equal(d05$se, d1$se)))
})

test_that("high-dim simultaneousCIs(bootstrap) accepts q in {0.25,0.5,1}; band center is q-invariant (#328)", {
	skip_on_cran()
	mkband <- function(q) {
		suppressWarnings(simultaneousCIs(
			.hd_fit_328(q),
			family = "cohort",
			method = "bootstrap",
			B = 200,
			seed = 1
		))
	}
	b025 <- mkband(0.25)
	b05 <- mkband(0.5)
	b1 <- mkband(1)
	for (b in list(b025, b05, b1)) {
		expect_identical(b$regime, "high-dimensional")
		expect_true(all(is.finite(b$ci$simultaneous_ci_low)))
		expect_true(all(is.finite(b$ci$simultaneous_ci_high)))
	}
	expect_equal(b1$ci$estimate, b05$ci$estimate, tolerance = 1e-9)
	expect_equal(b025$ci$estimate, b05$ci$estimate, tolerance = 1e-9)
})

test_that("debiasedATT() and simultaneousCIs() run on a d=0 (no-covariate) panel (#328)", {
	skip_if_not_installed("lme4")
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 0,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fit <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE
	)
	expect_lt(ncol(fit$internal$X_final), nrow(fit$internal$X_final))
	db <- debiasedATT(fit)
	expect_true(is.finite(db$att) && is.finite(db$se) && db$se > 0)
	expect_null(db$lambda_node)
	# Eq. `debiased.ols.identity`.
	et <- etwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		verbose = FALSE
	)
	expect_equal(db$att, et$att_hat, tolerance = 1e-4)

	sc <- simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		seed = 1
	)
	expect_identical(sc$regime, "fixed-p")
	expect_identical(nrow(sc$ci), 3L)
	fin <- is.finite(sc$ci$simultaneous_ci_low)
	expect_true(all(
		sc$ci$simultaneous_ci_low[fin] <= sc$ci$estimate[fin] &
			sc$ci$estimate[fin] <= sc$ci$simultaneous_ci_high[fin]
	))
})

test_that("debiasedATT() and simultaneousCIs() run on a G=1 (single-cohort) panel (#328)", {
	skip_if_not_installed("lme4")
	coefs <- genCoefs(
		G = 1,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	fit <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE
	)
	db <- debiasedATT(fit)
	expect_true(is.finite(db$att) && is.finite(db$se) && db$se > 0)
	# Eq. `debiased.ols.identity`.
	et <- etwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		verbose = FALSE
	)
	expect_equal(db$att, et$att_hat, tolerance = 1e-4)

	sc <- simultaneousCIs(fit, family = "cohort")
	expect_identical(nrow(sc$ci), 1L)
	# K = 1 collapses the simultaneous critical value to pointwise qnorm.
	expect_equal(sc$critical_value, sc$pointwise_critical_value)
	expect_equal(sc$critical_value, stats::qnorm(1 - 0.05 / 2))
})

test_that("tidy.simultaneous_cis returns the documented column schema (#328)", {
	skip_if_not_installed("lme4")
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 3
	)
	dat <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 3
	)
	fit <- fetwfe(
		pdata = dat$pdata,
		time_var = dat$time_var,
		unit_var = dat$unit_var,
		treatment = dat$treatment,
		response = dat$response,
		covs = dat$covs,
		q = 0.5,
		verbose = FALSE
	)
	expected_cols <- c(
		"term",
		"estimate",
		"conf.low",
		"conf.high",
		"pointwise.conf.low",
		"pointwise.conf.high"
	)
	for (fam in c("cohort", "event_study")) {
		for (meth in c("analytic", "bootstrap")) {
			sci <- suppressWarnings(simultaneousCIs(
				fit,
				family = fam,
				method = meth,
				seed = 1
			))
			td <- tidy(sci)
			info <- paste(fam, meth)
			expect_s3_class(td, "data.frame")
			expect_identical(names(td), expected_cols, info = info)
			expect_identical(nrow(td), nrow(sci$ci), info = info)
			expect_type(td$term, "character")
			expect_true(
				all(vapply(td[-1], is.numeric, NA)),
				info = info
			)
			expect_equal(td$estimate, sci$ci$estimate, info = info)
			expect_equal(td$conf.low, sci$ci$simultaneous_ci_low, info = info)
		}
	}
})

test_that("debiasedATTWithSimulatedData() returns the debiased_att schema, fixed-p and high-dim (#328)", {
	skip_on_cran()
	fields <- c("att", "se", "ci_low", "ci_high", "var_reg", "var_weight")
	check_schema <- function(dws, label) {
		expect_s3_class(dws, "debiased_att")
		expect_true(all(fields %in% names(dws)), info = label)
		expect_true(
			is.finite(dws$att) && is.finite(dws$se) && dws$se > 0,
			info = label
		)
		expect_true(
			dws$ci_low <= dws$att && dws$att <= dws$ci_high,
			info = label
		)
	}

	coefs_lp <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 2
	)
	dat_lp <- simulateData(
		coefs_lp,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 2
	)
	dws_lp <- debiasedATTWithSimulatedData(dat_lp, q = 0.5)
	check_schema(dws_lp, "fixed-p")
	expect_equal(
		unclass(dws_lp),
		unclass(debiasedATT(fetwfeWithSimulatedData(dat_lp, q = 0.5))),
		tolerance = 1e-9
	)

	coefs_hd <- genCoefs(
		G = 3,
		T = 5,
		d = 22,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	dat_hd <- simulateData(
		coefs_hd,
		N = 40,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dws_hd <- debiasedATTWithSimulatedData(dat_hd, q = 0.5)
	check_schema(dws_hd, "high-dim")
	expect_false(is.null(dws_hd$lambda_node))
})
