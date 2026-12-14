# Tests for the broom-package S3 methods registered in R/broom_methods.R.
#
# The generics `tidy` / `glance` / `augment` come from the `generics` package
# (which `broom` re-exports). The package itself only imports them; user code
# is expected to call them via `broom::` (or after `library(broom)`).
# Tests skip when `broom` isn't installed.

if (!requireNamespace("broom", quietly = TRUE)) {
	testthat::skip("broom not installed")
}

# ------------------------------------------------------------------------------
# Shared fixtures
# ------------------------------------------------------------------------------

# Reuse the small simulated regime from the existing class-method tests.
# Cohorts in the simulator's default setup adopt at times >= 2, so no unit is
# treated in period 1 and idCohorts() drops no rows; therefore
# nrow(sim$pdata) == res$N * res$T == nrow(res[$internal]$X_ints).
.simulated_setup <- function(seed = 20260515) {
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	list(coefs = coefs, sim = sim)
}

.broom_fixture_cache <- new.env(parent = emptyenv())
.broom_cached <- function(key, builder) {
	if (!exists(key, envir = .broom_fixture_cache, inherits = FALSE)) {
		assign(key, builder(), envir = .broom_fixture_cache)
	}
	get(key, envir = .broom_fixture_cache, inherits = FALSE)
}

.fetwfe_fixture <- function() {
	.broom_cached("fetwfe", function() {
		fetwfeWithSimulatedData(.simulated_setup()$sim)
	})
}

.etwfe_fixture <- function() {
	.broom_cached("etwfe", function() {
		etwfeWithSimulatedData(.simulated_setup()$sim)
	})
}

.betwfe_fixture <- function() {
	.broom_cached("betwfe", function() {
		betwfeWithSimulatedData(.simulated_setup()$sim)
	})
}

# ------------------------------------------------------------------------------
# tidy.<class>
# ------------------------------------------------------------------------------

test_that("tidy.fetwfe returns broom-schema columns with selected", {
	res <- .fetwfe_fixture()
	td <- broom::tidy(res)
	expect_s3_class(td, "data.frame")
	expect_named(
		td,
		c(
			"term",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high",
			"selected"
		)
	)
	expect_equal(nrow(td), res$R + 1L)
	expect_equal(td$term[1], "ATT")
	expect_match(td$term[-1], "^Cohort ")
	# Cohort rows are sorted ascending by NUMERIC cohort label. Note
	# `sort()` on character is lexicographic, which would give the wrong
	# answer for cohort labels ≥ 10 (see GitHub #53, fixed in v1.9.3 by
	# the composite numeric-first sort key). Assert numeric ordering
	# explicitly so this test catches any future regression on panels
	# with ≥ 10 cohorts.
	cohort_labels <- sub("^Cohort ", "", td$term[-1])
	expect_equal(as.numeric(cohort_labels), sort(as.numeric(cohort_labels)))
})

test_that("tidy.fetwfe_etwfe has no selected column (no regularized selection)", {
	res <- .etwfe_fixture()
	td <- broom::tidy(res)
	expect_false("selected" %in% names(td))
	expect_named(
		td,
		c(
			"term",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high"
		)
	)
	expect_equal(nrow(td), res$R + 1L)
})

test_that("tidy.betwfe has selected column", {
	res <- .betwfe_fixture()
	td <- broom::tidy(res)
	expect_true("selected" %in% names(td))
	expect_equal(nrow(td), res$R + 1L)
})

test_that("broom::tidy(..., conf.int = FALSE) omits CI columns", {
	res <- .fetwfe_fixture()
	td <- broom::tidy(res, conf.int = FALSE)
	expect_false("conf.low" %in% names(td))
	expect_false("conf.high" %in% names(td))
	# Other broom columns remain.
	expect_true(all(
		c("term", "estimate", "std.error", "statistic", "p.value") %in%
			names(td)
	))
})

test_that("broom::tidy() respects custom conf.level", {
	res <- .fetwfe_fixture()
	td_default <- broom::tidy(res, conf.level = 0.95)
	td_wide <- broom::tidy(res, conf.level = 0.99)
	# 99% CI must be at least as wide as 95% CI for every row.
	expect_true(all(
		(td_wide$conf.high - td_wide$conf.low) >=
			(td_default$conf.high - td_default$conf.low) - 1e-10
	))
	# The ATT row (row 1) must be STRICTLY wider, not merely not-narrower.
	#
	# Load-bearing since #439: the ATT row's interval now comes from the shared
	# `.att_wald_ci()`, and this is the only END-TO-END witness that this call
	# site's `conf.level` reaches the arithmetic at all. Under the `>=` above it
	# passes by EQUALITY, so a `.att_wald_ci()` that ignored its `alpha` and
	# hard-coded 0.05 would go undetected here.
	#
	# The cohort rows deliberately stay `>=`: they pass through the fit-time
	# `catt_df` bounds (#197 Option B) and do not vary with `conf.level`, so a
	# strict test on them would be wrong, not merely stronger.
	expect_equal(td_default$term[1], "ATT")
	expect_gt(res$att_se, 0) # guard: the strict test is vacuous if se == 0
	expect_gt(
		td_wide$conf.high[1] - td_wide$conf.low[1],
		td_default$conf.high[1] - td_default$conf.low[1]
	)
})

test_that("broom::tidy() propagates NA std.error to statistic and p.value", {
	res <- .fetwfe_fixture()
	# Force a row to have NA SE and verify propagation.
	res$catt_df$se[1] <- NA_real_
	res$catt_df$p_value[1] <- NA_real_
	td <- broom::tidy(res)
	expect_true(is.na(td$std.error[2]))
	expect_true(is.na(td$statistic[2]))
	expect_true(is.na(td$p.value[2]))
})

# ------------------------------------------------------------------------------
# glance.<class>
# ------------------------------------------------------------------------------

test_that("glance.fetwfe returns 16 columns including lambda_star and lambda_selection", {
	res <- .fetwfe_fixture()
	gl <- broom::glance(res)
	expect_s3_class(gl, "data.frame")
	expect_equal(nrow(gl), 1L)
	expect_named(
		gl,
		c(
			"nobs",
			"n_units",
			"n_periods",
			"n_cohorts",
			"n_covs",
			"n_features",
			"lambda_star",
			"lambda_star_model_size",
			# v1.13.0 (#164): lambda-selection method provenance.
			"lambda_selection",
			"cv_folds",
			"cv_seed",
			"sig_eps_sq",
			"sig_eps_c_sq",
			"alpha",
			"se_type",
			"indep_counts_used"
		)
	)
	expect_equal(gl$nobs, res$N * res$T)
	expect_equal(gl$n_units, res$N)
	expect_equal(gl$n_periods, res$T)
})

test_that("glance.fetwfe_etwfe omits lambda_star columns (11 columns)", {
	res <- .etwfe_fixture()
	gl <- broom::glance(res)
	expect_equal(nrow(gl), 1L)
	expect_false("lambda_star" %in% names(gl))
	expect_false("lambda_star_model_size" %in% names(gl))
	expect_named(
		gl,
		c(
			"nobs",
			"n_units",
			"n_periods",
			"n_cohorts",
			"n_covs",
			"n_features",
			"sig_eps_sq",
			"sig_eps_c_sq",
			"alpha",
			"se_type",
			"indep_counts_used"
		)
	)
})

test_that("glance.betwfe matches fetwfe schema (16 columns)", {
	res <- .betwfe_fixture()
	gl <- broom::glance(res)
	expect_equal(ncol(gl), 16L)
	expect_true("lambda_star" %in% names(gl))
	expect_true("lambda_selection" %in% names(gl))
})

# ------------------------------------------------------------------------------
# augment.<class>
# ------------------------------------------------------------------------------

test_that("fitted objects carry y_mean and response_col_name slots", {
	setup <- .simulated_setup()
	for (res in list(.fetwfe_fixture(), .etwfe_fixture(), .betwfe_fixture())) {
		expect_true(is.numeric(res$y_mean))
		expect_equal(length(res$y_mean), 1L)
		expect_equal(res$y_mean, mean(setup$sim$pdata$y))
		expect_identical(res$response_col_name, "y")
	}
})

test_that("augment.fetwfe returns data + .fitted + .resid with reconstruction", {
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	aug <- broom::augment(res, data = setup$sim$pdata)
	expect_s3_class(aug, "data.frame")
	expect_equal(nrow(aug), nrow(setup$sim$pdata))
	expect_true(all(c(".fitted", ".resid") %in% names(aug)))
	expect_true(is.numeric(aug$.fitted))
	expect_true(is.numeric(aug$.resid))
	# NOTE: the round-trip identity `.fitted + .resid == y` is tautological
	# — `.resid` is defined as `y - .fitted`, so this holds by construction
	# even when `.fitted` is glued to the wrong rows (the augment row-order
	# bug fixed in PR #48). The load-bearing correctness check for row
	# alignment lives in the "augment aligns rows to X_ints regardless of
	# input row order" block below. The assertion here is kept as a guard
	# against NaN propagation or factor coercion accidents, not as a
	# correctness check. See issue #57.
	expect_equal(aug$.fitted + aug$.resid, aug$y, tolerance = 1e-8)
})

test_that("augment errors without data argument", {
	res <- .fetwfe_fixture()
	expect_error(broom::augment(res), "data")
})

test_that("augment errors when fitted object lacks response_col_name slot", {
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	# Simulate a fitted object from a pre-1.9.0 dev build (no slot).
	res$response_col_name <- NULL
	expect_error(
		broom::augment(res, data = setup$sim$pdata),
		"response_col_name"
	)
})

test_that("augment errors when response column is missing from data", {
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	# Drop the response column from `data` so the lookup fails.
	data_without_y <- setup$sim$pdata
	data_without_y$y <- NULL
	expect_error(
		broom::augment(res, data = data_without_y),
		"response column 'y'"
	)
})

test_that("augment errors when data row count cannot be reconciled with fit", {
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	# 10 arbitrary rows from the panel won't form a balanced panel idCohorts
	# can process; the error propagates out of idCohorts.
	bad_data <- setup$sim$pdata[1:10, , drop = FALSE]
	expect_error(broom::augment(res, data = bad_data))
})

test_that("augment aligns rows to X_ints regardless of input row order", {
	# Latent-bug guard: if the user's `data` is in a different row order
	# from what the estimator sorted into when building X_ints, augment must
	# sort `data` to (unit, time) order so .fitted[i] corresponds to the
	# same observation as data[i, ]. Without this sort, .fitted gets glued
	# to the wrong rows and downstream interpretation is silently wrong.
	# (The `.fitted + .resid == y` round-trip holds by construction even
	# under misalignment, so a stronger check is needed.)
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	aug_orig <- broom::augment(res, data = setup$sim$pdata)
	set.seed(99)
	shuf_idx <- sample(nrow(setup$sim$pdata))
	aug_shuf <- broom::augment(res, data = setup$sim$pdata[shuf_idx, ])
	# Match shuffled output back to original by (unit, time) and check
	# .fitted values.
	key_o <- paste(aug_orig$unit, aug_orig$time, sep = "_")
	key_s <- paste(aug_shuf$unit, aug_shuf$time, sep = "_")
	m <- match(key_o, key_s)
	expect_equal(aug_orig$.fitted, aug_shuf$.fitted[m])
})

test_that("augment works with factor covariates in the user's data", {
	skip_if_not_installed("lme4")
	# Factor covariates: the estimator expands them to dummies internally
	# via processFactors() during fitting; the user's pdata keeps the
	# original factor column. augment should produce correct fitted values
	# (computed from the pre-expanded X_ints) and return the panel with
	# the factor column intact.
	setup <- .simulated_setup()
	pdata <- setup$sim$pdata
	# Random factor with period-1 variation across units.
	set.seed(13)
	unit_to_group <- setNames(
		sample(c("a", "b", "c"), length(unique(pdata$unit)), replace = TRUE),
		unique(pdata$unit)
	)
	pdata$group <- factor(unit_to_group[pdata$unit])
	res <- fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2", "group"),
		q = 0.5,
		verbose = FALSE
	)
	# Stored covs slot keeps the ORIGINAL covs (pre-expansion), not the
	# dummy column names — so idCohorts in augment can find the right cols.
	expect_identical(res$covs, c("cov1", "cov2", "group"))
	aug <- broom::augment(res, data = pdata)
	expect_equal(nrow(aug), nrow(pdata))
	# Round-trip holds (sanity, not row-alignment proof — see preceding test).
	expect_equal(aug$.fitted + aug$.resid, aug$y, tolerance = 1e-8)
	expect_equal(mean(aug$.resid), 0, tolerance = 1e-8)
	# Factor column is preserved in the output.
	expect_true("group" %in% names(aug))
	expect_s3_class(aug$group, "factor")
})

test_that("augment auto-trims first-period-treated units when present in data", {
	skip_if_not_installed("lme4")
	setup <- .simulated_setup()
	# Take the simulated panel and mark one never-treated unit as treated at
	# time 1, simulating a real-data panel that needs idCohorts trimming.
	# The estimator will drop this unit at fit time; augment should drop the
	# same rows when given the original (pre-trim) panel.
	pdata <- setup$sim$pdata
	# Pick a unit that's never treated in the simulator output.
	never_treated_units <- unique(
		pdata$unit[
			vapply(
				unique(pdata$unit),
				function(u) {
					all(pdata$treatment[pdata$unit == u] == 0)
				},
				logical(1)
			)
		]
	)
	skip_if(
		length(never_treated_units) == 0,
		"no never-treated units in fixture"
	)
	u <- never_treated_units[1]
	# Treatment must be absorbing (once treated, always treated), so set it
	# to 1 for all of this unit's periods. The estimator will detect that
	# treatment began at time 1 and drop the unit.
	pdata$treatment[pdata$unit == u] <- 1L

	# Fit on the modified panel — fetwfe internally drops the period-1-treated
	# unit, so X_ints has (N - 1) * T rows.
	expect_warning(
		res <- fetwfe(
			pdata = pdata,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = c("cov1", "cov2"),
			q = 0.5,
			verbose = FALSE
		),
		"treated in the first time period"
	)
	# Passing the original (un-trimmed) panel — augment should auto-trim.
	expect_warning(
		aug <- broom::augment(res, data = pdata),
		"treated in the first time period"
	)
	expect_equal(nrow(aug), res$N * res$T)
	expect_true(all(c(".fitted", ".resid") %in% names(aug)))
	# Dropped unit should not appear in the augmented output.
	expect_false(u %in% aug$unit)
	# Round-trip property still holds on the trimmed panel.
	expect_equal(aug$.fitted + aug$.resid, aug$y, tolerance = 1e-8)
	expect_equal(mean(aug$.resid), 0, tolerance = 1e-8)
})

# ------------------------------------------------------------------------------
# Issue #116 Gap 3: neither `.fitted + .resid == y` nor `mean(.resid) == 0` in
# the auto-trim test above detects row misalignment (both are invariant to row
# order). This test runs the permutation-invariance lock on an auto-trimmed fit
# so a regression in augment()'s (unit, time) re-sort along the trim path is
# caught.
# ------------------------------------------------------------------------------
test_that("augment row order is invariant after auto-trim of first-period-treated units", {
	skip_if_not_installed("lme4")
	setup <- .simulated_setup()
	pdata <- setup$sim$pdata
	# Mark one never-treated unit as treated at time 1, so the estimator and
	# augment both auto-drop it (same pattern as the auto-trim test above).
	never_treated_units <- unique(
		pdata$unit[
			vapply(
				unique(pdata$unit),
				function(u) {
					all(pdata$treatment[pdata$unit == u] == 0)
				},
				logical(1)
			)
		]
	)
	skip_if(
		length(never_treated_units) == 0,
		"no never-treated units in fixture"
	)
	u <- never_treated_units[1]
	# Treatment is absorbing: set it to 1 for all of this unit's periods so
	# the estimator detects first-period treatment and drops the unit.
	pdata$treatment[pdata$unit == u] <- 1L

	# Fit on the modified panel; the trim warns, so suppress.
	res <- suppressWarnings(fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		q = 0.5,
		verbose = FALSE
	))

	# augment the original panel and a row-shuffled copy of the SAME panel;
	# augment re-warns via its internal idCohorts(), so suppress both.
	aug_orig <- suppressWarnings(broom::augment(res, data = pdata))
	set.seed(116)
	shuf_idx <- sample(nrow(pdata))
	aug_shuf <- suppressWarnings(
		broom::augment(res, data = pdata[shuf_idx, ])
	)

	# Match the shuffled output back to the original by (unit, time) -- the
	# genuine row-order lock.
	key_o <- paste(aug_orig$unit, aug_orig$time, sep = "_")
	key_s <- paste(aug_shuf$unit, aug_shuf$time, sep = "_")
	m <- match(key_o, key_s)
	expect_false(anyNA(m))
	expect_equal(aug_orig$.fitted, aug_shuf$.fitted[m])
	# The auto-dropped unit must be absent from both outputs, and the row
	# count must equal the trimmed-fit dimensions.
	expect_false(u %in% aug_orig$unit)
	expect_false(u %in% aug_shuf$unit)
	expect_equal(nrow(aug_orig), res$N * res$T)
	expect_equal(nrow(aug_shuf), res$N * res$T)
})

test_that("augment.fetwfe_etwfe and augment.betwfe work with flat X_ints slot", {
	setup <- .simulated_setup()
	res_etwfe <- .etwfe_fixture()
	aug_etwfe <- broom::augment(res_etwfe, data = setup$sim$pdata)
	expect_equal(
		aug_etwfe$.fitted + aug_etwfe$.resid,
		aug_etwfe$y,
		tolerance = 1e-8
	)

	res_betwfe <- .betwfe_fixture()
	aug_betwfe <- broom::augment(res_betwfe, data = setup$sim$pdata)
	expect_equal(
		aug_betwfe$.fitted + aug_betwfe$.resid,
		aug_betwfe$y,
		tolerance = 1e-8
	)
})

test_that("augment restores the fitted intercept with zero-mean residuals across estimators (#591)", {
	# Slow multi-estimator augment intercept check (#495).
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 591
	)
	sim <- simulateData(
		coefs,
		N = 90,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 591
	)
	pd <- sim$pdata
	# Shift covariates and response away from zero so omitting either
	# -sum(colMeans(X_ints) * beta) or +y_mean causes a large residual bias.
	pd$cov1 <- pd$cov1 + 10
	pd$cov2 <- pd$cov2 - 5
	pd$y <- pd$y + 3

	base_args <- list(
		pdata = pd,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)
	gls_args <- c(base_args, list(sig_eps_sq = 1, sig_eps_c_sq = 0.5))

	fits <- list(
		fetwfe_gls_cv = do.call(
			fetwfe,
			c(gls_args, list(gls = TRUE, lambda_selection = "cv"))
		),
		fetwfe_gls_bic = do.call(
			fetwfe,
			c(gls_args, list(gls = TRUE, lambda_selection = "bic"))
		),
		fetwfe_ols_cv = do.call(
			fetwfe,
			c(base_args, list(gls = FALSE, lambda_selection = "cv"))
		),
		fetwfe_add_ridge = do.call(
			fetwfe,
			c(gls_args, list(add_ridge = TRUE))
		),
		fetwfe_no_covs = do.call(
			fetwfe,
			modifyList(gls_args, list(covs = character(0)))
		),
		etwfe_gls = do.call(etwfe, gls_args),
		etwfe_ols = do.call(
			etwfe,
			c(base_args, list(sig_eps_sq = 1, sig_eps_c_sq = 0))
		),
		betwfe_cv = do.call(
			betwfe,
			c(gls_args, list(lambda_selection = "cv"))
		),
		betwfe_bic = do.call(
			betwfe,
			c(gls_args, list(lambda_selection = "bic"))
		)
	)

	for (nm in names(fits)) {
		aug <- broom::augment(fits[[nm]], data = pd)
		expect_length(aug$.fitted, nrow(pd))
		expect_true(all(is.finite(aug$.fitted)), info = nm)
		expect_equal(mean(aug$.resid), 0, tolerance = 1e-8, info = nm)
		X_nm <- fetwfe:::.get_X_ints(fits[[nm]])
		expect_equal(
			aug$.fitted,
			fits[[nm]]$y_mean +
				as.vector(
					scale(X_nm, center = TRUE, scale = FALSE) %*%
						fits[[nm]]$beta_hat
				),
			tolerance = 1e-8,
			info = nm
		)
	}
})

test_that("augment matches independent lm.fit() and hand-whitened GLS fitted values (#591)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 591
	)
	sim <- simulateData(
		coefs,
		N = 90,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 591
	)
	pd <- sim$pdata
	pd$cov1 <- pd$cov1 + 10
	pd$cov2 <- pd$cov2 - 5
	pd$y <- pd$y + 3
	pd_sorted <- pd[order(pd$unit, pd$time), , drop = FALSE]

	# OLS reference (sig_eps_c_sq = 0): compare element-wise against stats::lm.fit().
	ef_ols <- etwfe(
		pdata = pd,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0,
		verbose = FALSE
	)
	aug_ols <- broom::augment(ef_ols, data = pd)
	lm_ref <- stats::lm.fit(cbind(1, ef_ols$X_ints), pd_sorted$y)
	expect_equal(
		aug_ols$.fitted,
		unname(lm_ref$fitted.values),
		tolerance = 1e-8
	)
	expect_equal(aug_ols$.resid, unname(lm_ref$residuals), tolerance = 1e-8)

	# GLS reference (sig_eps_sq = 1, sig_eps_c_sq = 0.5): hand-whitened block-GLS
	# with an explicit intercept column via qr.solve().
	ef_gls <- etwfe(
		pdata = pd,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		verbose = FALSE
	)
	aug_gls <- broom::augment(ef_gls, data = pd)
	T_val <- ef_gls$T
	N_val <- ef_gls$N
	Sigma <- diag(1, T_val) + matrix(0.5, T_val, T_val)
	eig <- eigen(Sigma, symmetric = TRUE)
	S_inv_half <- eig$vectors %*% diag(1 / sqrt(eig$values)) %*% t(eig$vectors)
	X_int_gls <- cbind(1, ef_gls$X_ints)
	Xw <- X_int_gls
	yw <- pd_sorted$y
	for (i in seq_len(N_val)) {
		idx <- ((i - 1L) * T_val + 1L):(i * T_val)
		Xw[idx, ] <- S_inv_half %*% X_int_gls[idx, , drop = FALSE]
		yw[idx] <- as.vector(S_inv_half %*% pd_sorted$y[idx])
	}
	gls_coef <- qr.solve(Xw, yw)
	gls_fitted <- as.vector(X_int_gls %*% gls_coef)
	expect_equal(aug_gls$.fitted, gls_fitted, tolerance = 1e-8)
	expect_equal(aug_gls$.resid, pd_sorted$y - gls_fitted, tolerance = 1e-8)
})

# ------------------------------------------------------------------------------
# tidy.eventStudy and tidy.FETWFE_tes
# ------------------------------------------------------------------------------

test_that("tidy.eventStudy returns broom-schema columns", {
	res <- .fetwfe_fixture()
	es <- eventStudy(res)
	td <- broom::tidy(es)
	expect_s3_class(td, "data.frame")
	expect_named(
		td,
		c(
			"term",
			"event_time",
			"n_cohorts",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			"conf.low",
			"conf.high"
		)
	)
	expect_equal(nrow(td), nrow(es))
	expect_match(td$term, "^e\\d+$")
	expect_identical(td$term, paste0("e", es$event_time))
})

test_that("tidy.eventStudy respects conf.int = FALSE", {
	res <- .fetwfe_fixture()
	es <- eventStudy(res)
	td <- broom::tidy(es, conf.int = FALSE)
	expect_false("conf.low" %in% names(td))
	expect_false("conf.high" %in% names(td))
})

test_that("tidy.eventStudy passes through the object's ci_low/ci_high (Option B, #197)", {
	# As of #197 (Option B), tidy.eventStudy() PASSES THROUGH the eventStudy
	# object's stored `ci_low` / `ci_high` (reflecting the fit's `ci_type`)
	# rather than recomputing `estimate +/- z * se` at `conf.level`. So the CI
	# columns equal `es$ci_low` / `es$ci_high` and do NOT change with
	# `conf.level`. (This is the cross-surface-consistency fix: tidy now agrees
	# with print / summary / plot / simultaneousCIs under the default.)
	res <- .fetwfe_fixture() # default ci_type = "simultaneous"
	es <- eventStudy(res)
	fin <- is.finite(es$se)

	td_95 <- broom::tidy(es, conf.level = 0.95)
	td_99 <- broom::tidy(es, conf.level = 0.99)

	# Pass-through: CI columns equal the object's stored bounds (finite rows).
	expect_equal(td_95$conf.low[fin], es$ci_low[fin])
	expect_equal(td_95$conf.high[fin], es$ci_high[fin])
	# conf.level no longer alters the event-study CI columns (pass-through).
	expect_equal(td_99$conf.low, td_95$conf.low)
	expect_equal(td_99$conf.high, td_95$conf.high)
})

test_that("tidy.eventStudy localizes error when required columns are missing", {
	# Parallels the guard PR #150 added to tidy.cohortStudy(). If a user
	# mutated the `eventStudy` frame to drop a required column, the call
	# should report which column is missing rather than producing a
	# cryptic "differing number of rows" error from `data.frame()`.
	res <- .fetwfe_fixture()
	es <- eventStudy(res)
	# Drop a single required column.
	es_broken <- es
	es_broken$se <- NULL
	expect_error(
		broom::tidy(es_broken),
		"tidy.eventStudy(): input is missing required columns: se. If you have mutated the `eventStudy` object",
		fixed = TRUE
	)
	# Drop two required columns; both are listed in the error message.
	es_broken2 <- es
	es_broken2$se <- NULL
	es_broken2$p_value <- NULL
	expect_error(
		broom::tidy(es_broken2),
		"missing required columns: se, p_value"
	)
	# As of #197 (Option B) the CI columns ARE required: tidy.eventStudy()
	# now PASSES THROUGH `ci_low` / `ci_high` (reflecting the fit's `ci_type`)
	# rather than recomputing them, so dropping them fires the guard.
	es_no_ci <- es
	es_no_ci$ci_low <- NULL
	es_no_ci$ci_high <- NULL
	expect_error(
		broom::tidy(es_no_ci),
		"missing required columns: ci_low, ci_high"
	)
})

test_that("tidy.eventStudy validates conf.int and conf.level", {
	es <- eventStudy(.fetwfe_fixture())
	for (bad_ci in list(NA, "yes", c(TRUE, FALSE), 1)) {
		expect_error(
			broom::tidy(es, conf.int = bad_ci),
			"`conf.int`",
			fixed = TRUE
		)
	}
	for (bad_lvl in c(1.5, 0)) {
		expect_error(
			broom::tidy(es, conf.level = bad_lvl),
			"`conf.level`",
			fixed = TRUE
		)
	}
})

test_that("tidy.eventStudy handles zero-row inputs", {
	es0 <- eventStudy(.fetwfe_fixture())[0, , drop = FALSE]
	for (ci in c(TRUE, FALSE)) {
		td0 <- broom::tidy(es0, conf.int = ci)
		expected_cols <- c(
			"term",
			"event_time",
			"n_cohorts",
			"estimate",
			"std.error",
			"statistic",
			"p.value",
			if (ci) c("conf.low", "conf.high")
		)
		expect_identical(class(td0), "data.frame")
		expect_identical(nrow(td0), 0L)
		expect_named(td0, expected_cols)
		expect_identical(td0$term, character(0))
		expect_identical(td0$statistic, numeric(0))
	}
})

test_that(".tidy_effect_table() rejects callers whose required omits read columns", {
	es <- eventStudy(.fetwfe_fixture())
	full_required <- c(
		"event_time",
		"estimate",
		"se",
		"ci_low",
		"ci_high",
		"p_value"
	)
	for (col in c("estimate", "se", "p_value", "ci_low", "ci_high")) {
		expect_error(
			fetwfe:::.tidy_effect_table(
				x = es,
				caller = "tidy.eventStudy",
				object_label = "the `eventStudy` object",
				required = setdiff(full_required, col),
				term_fn = function(df) paste0("e", .subset2(df, "event_time"))
			),
			paste0("missing: ", col),
			fixed = TRUE
		)
	}
	expect_error(
		fetwfe:::.tidy_effect_table(
			x = es,
			caller = "tidy.eventStudy",
			object_label = "the `eventStudy` object",
			required = c("estimate", "se", "ci_low", "ci_high", "p_value"),
			term_fn = function(df) paste0("e", .subset2(df, "event_time")),
			leading_cols = "event_time"
		),
		"missing: event_time",
		fixed = TRUE
	)
})

test_that("effect-table tidy methods delegate through .tidy_effect_table() (#614)", {
	fit <- .fetwfe_fixture()
	objects <- list(
		eventStudy = eventStudy(fit),
		cohortStudy = cohortStudy(fit),
		cohortTimeATTs = cohortTimeATTs(fit)
	)
	helper <- fetwfe:::.tidy_effect_table
	for (nm in names(objects)) {
		obj <- objects[[nm]]
		plain <- broom::tidy(obj)
		expect_true(
			nrow(plain) > 0L && all(is.finite(plain$estimate)),
			info = nm
		)
		shifted <- with_mocked_bindings(
			broom::tidy(obj),
			.tidy_effect_table = function(...) {
				out <- helper(...)
				out$estimate <- out$estimate + 1000
				out
			},
			.package = "fetwfe"
		)
		expect_equal(shifted$estimate, plain$estimate + 1000, info = nm)
	}
})

test_that("FETWFE_tes carries cohort_times slot (simulator convention)", {
	setup <- .simulated_setup()
	tes <- getTes(setup$coefs)
	expect_true(!is.null(tes$cohort_times))
	# Simulator convention: cohort g adopts at calendar time g + 1.
	expect_equal(tes$cohort_times, as.integer(seq_len(tes$R) + 1L))
})

test_that("FETWFE_tes cohort_times agree with simulateData()'s actual cohort assignment (assertion guarding the convention)", {
	# Cross-class invariant: `getTes(coefs)$cohort_times` is supposed to label
	# cohorts the same way `fetwfe(simulateData(coefs))$catt_df$cohort` does,
	# so `tidy.FETWFE_tes` rows align with `tidy.<estimator>` rows on the
	# same simulated panel. If `simulateData()` ever changes its cohort-
	# assignment scheme (e.g., adopts at non-sequential times), this test
	# fails and `getTes()` needs to be updated to derive `cohort_times` from
	# whatever new convention the simulator uses.
	setup <- .simulated_setup()
	res <- .fetwfe_fixture()
	tes <- getTes(setup$coefs)
	# `catt_df$cohort` is character ("2", "3", ...); coerce to integer for
	# comparison.
	cohort_labels_from_fit <- as.integer(res$catt_df$cohort)
	expect_equal(cohort_labels_from_fit, tes$cohort_times)
})

test_that("tidy.FETWFE_tes labels cohorts by adoption time (matches estimator tidy)", {
	setup <- .simulated_setup()
	tes <- getTes(setup$coefs)
	td <- broom::tidy(tes)
	# Cohort labels should be the adoption times, not 1..R indices.
	expect_equal(td$term[-1], paste0("Cohort ", tes$cohort_times))
})

test_that("tidy.FETWFE_tes has NA_real_ for SE columns and Cohort <time> terms", {
	setup <- .simulated_setup()
	tes <- getTes(setup$coefs)
	td <- broom::tidy(tes)
	expect_equal(nrow(td), length(tes$actual_cohort_tes) + 1L)
	expect_equal(td$term[1], "ATT_true")
	expect_match(td$term[-1], "^Cohort \\d+$")
	# All SE-related columns are numeric NA, not logical NA.
	expect_true(is.numeric(td$std.error))
	expect_true(is.numeric(td$p.value))
	expect_true(all(is.na(td$std.error)))
	expect_true(all(is.na(td$statistic)))
	expect_true(all(is.na(td$p.value)))
	expect_true(all(is.na(td$conf.low)))
	expect_true(all(is.na(td$conf.high)))
	# Estimates are the real true ATT + cohort effects.
	expect_equal(td$estimate[1], tes$att_true)
	expect_equal(td$estimate[-1], tes$actual_cohort_tes)
})

# ------------------------------------------------------------------------------
# Dispatch
# ------------------------------------------------------------------------------

test_that("broom S3 methods dispatch correctly for fetwfe / fetwfe_etwfe / betwfe", {
	skip_if_not_installed("broom")
	# Replaces a prior tautology (calling `broom::tidy(res)` twice and
	# asserting identity) that passed even when no S3 method was
	# registered. Issue #57.
	#
	# This test exercises actual S3 dispatch through the broom generics
	# rather than just `getS3method()` lookup. The distinction matters:
	# `getS3method(generic, class, optional = TRUE)` finds a method by
	# name (`paste(generic, class, sep = ".")`) in the package namespace
	# even when the `S3method(generic, class)` line is missing from
	# NAMESPACE — so it does NOT catch missing-registration regressions.
	# Calling `broom::tidy(res)` and checking the result, by contrast,
	# routes through R's S3 dispatch table, which DOES use the NAMESPACE
	# registration. Mutation test: remove an `S3method(...)` line from
	# NAMESPACE; the corresponding `broom::tidy/glance/augment` call
	# below falls through to the broom default (returns a character
	# error message instead of a data.frame), and the `expect_s3_class`
	# assertion fails.
	setup <- .simulated_setup()
	fits <- list(
		fetwfe = .fetwfe_fixture(),
		etwfe = .etwfe_fixture(),
		betwfe = .betwfe_fixture()
	)
	for (cls in names(fits)) {
		res <- fits[[cls]]
		expect_s3_class(broom::tidy(res), "data.frame")
		expect_s3_class(broom::glance(res), "data.frame")
		expect_s3_class(
			broom::augment(res, data = setup$sim$pdata),
			"data.frame"
		)
	}
	# Belt-and-suspenders: also confirm the method name lookups succeed
	# (catches renames even when registration is intact).
	for (cls in c("fetwfe", "fetwfe_etwfe", "betwfe")) {
		for (gen in c("tidy", "glance", "augment")) {
			expect_false(
				is.null(getS3method(gen, cls, optional = TRUE)),
				info = paste0("Missing S3 method: ", gen, ".", cls)
			)
		}
	}
	# event-study + cohort-level tidy methods.
	es <- eventStudy(fits$fetwfe)
	expect_s3_class(broom::tidy(es), "data.frame")
	expect_false(
		is.null(getS3method("tidy", "eventStudy", optional = TRUE))
	)
	expect_false(
		is.null(getS3method("tidy", "FETWFE_tes", optional = TRUE))
	)
})

# ------------------------------------------------------------------------------
# tidy.FETWFE_tes broom-convention args (#84 item 14)
# ------------------------------------------------------------------------------
test_that("tidy.FETWFE_tes accepts conf.int and conf.level (#84 item 14)", {
	coefs <- genCoefs(
		G = 3,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 42
	)
	tes <- getTes(coefs)
	expect_s3_class(tes, "FETWFE_tes")

	# Default behavior: backward-compatible. CI columns included with NA values.
	td <- broom::tidy(tes)
	expect_true("conf.low" %in% names(td))
	expect_true("conf.high" %in% names(td))
	expect_true(all(is.na(td$conf.low)))
	expect_true(all(is.na(td$conf.high)))

	# conf.int = FALSE: CI columns dropped entirely.
	td_no_ci <- broom::tidy(tes, conf.int = FALSE)
	expect_false("conf.low" %in% names(td_no_ci))
	expect_false("conf.high" %in% names(td_no_ci))

	# conf.level accepted (validated but unused; output unchanged regardless).
	td_90 <- broom::tidy(tes, conf.int = TRUE, conf.level = 0.9)
	expect_identical(td, td_90)

	# conf.level is also ignored under conf.int = FALSE.
	td_no_ci_99 <- broom::tidy(tes, conf.int = FALSE, conf.level = 0.99)
	expect_identical(td_no_ci, td_no_ci_99)

	# Invalid conf.level errors via stopifnot.
	expect_error(broom::tidy(tes, conf.level = 1.5))
	expect_error(broom::tidy(tes, conf.level = 0))
})

# ------------------------------------------------------------------------------
# Item 5 (issue #84): augment.<class> dispatches successfully with a
# se_type = "cluster" fit. augment() only uses `beta_hat` (SE-independent),
# but the dispatch path with a cluster-SE fit hadn't been exercised before
# this test — the per-class augment.* methods route through the same
# `.augment_estimator_output` helper regardless of the SE route, so the
# correctness invariants (row alignment, `.fitted + .resid == y`) carry over.
# This test locks the dispatch path against future regressions that might
# accidentally couple augment() to the SE route.
# ------------------------------------------------------------------------------
test_that("augment.fetwfe dispatches with se_type = 'cluster' fit", {
	setup <- .simulated_setup()
	res <- fetwfeWithSimulatedData(setup$sim, se_type = "cluster")
	aug <- broom::augment(res, data = setup$sim$pdata)
	expect_s3_class(aug, "data.frame")
	expect_equal(nrow(aug), nrow(setup$sim$pdata))
	expect_true(all(c(".fitted", ".resid") %in% names(aug)))
	expect_true(is.numeric(aug$.fitted))
	expect_true(is.numeric(aug$.resid))
	expect_true(all(is.finite(aug$.fitted)))
})

# ------------------------------------------------------------------------------
# Item 6 (issue #84): augment.<class> dispatches successfully when the fit
# was constructed with `indep_counts` supplied. `fetwfeWithSimulatedData()`
# always passes the simulator's `indep_counts` through (the sim object
# carries one), so this fixture automatically exercises the indep-counts
# code path; the test pins augment() against any future regression that
# might cause indep-counts-bearing fits to lack the augment metadata slots.
# ------------------------------------------------------------------------------
test_that("augment.fetwfe dispatches when indep_counts was supplied", {
	setup <- .simulated_setup()
	# Sanity: the simulator's indep_counts is a valid integer vector that
	# fetwfeWithSimulatedData() will pass through.
	expect_true(is.numeric(setup$sim$indep_counts))
	expect_true(all(setup$sim$indep_counts >= 0))

	res <- .fetwfe_fixture()
	# The fit carries the indep-counts-used flag set to TRUE.
	expect_true(isTRUE(res$indep_counts_used))

	aug <- broom::augment(res, data = setup$sim$pdata)
	expect_s3_class(aug, "data.frame")
	expect_equal(nrow(aug), nrow(setup$sim$pdata))
	expect_true(all(c(".fitted", ".resid") %in% names(aug)))
	expect_true(is.numeric(aug$.fitted))
	expect_true(all(is.finite(aug$.fitted)))
})

# ------------------------------------------------------------------------------
# (#185 G5): tidy.eventStudy()'s own required-columns guard. The validator path
# (missing fit slots at eventStudy() construction) is covered in
# test-event-study-no-silent-swallow-174.R; this exercises the guard at the
# tidy layer, on an eventStudy frame that is missing a required column.
# ------------------------------------------------------------------------------
test_that("tidy.eventStudy errors clearly when a required column is missing (#185 G5)", {
	skip_if_not_installed("broom")
	es <- data.frame(
		event_time = 0:1,
		n_cohorts = c(2L, 2L),
		estimate = c(0.10, 0.20),
		se = c(0.05, 0.06),
		ci_low = c(0.00, 0.08),
		ci_high = c(0.20, 0.32),
		p_value = c(0.045, 0.030)
	)
	class(es) <- c("eventStudy", "data.frame")
	# Positive control: the complete frame tidies without error.
	expect_no_error(broom::tidy(es))
	# Drop a required column -> the tidy-layer guard fires with a clear message.
	es$se <- NULL
	expect_error(
		broom::tidy(es),
		"tidy.eventStudy(): input is missing required columns: se",
		fixed = TRUE
	)
})
