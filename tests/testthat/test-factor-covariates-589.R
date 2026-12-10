# Regression tests for #589: factor covariate preprocessing in `processFactors()`
# and `prepXints()` across `fetwfe()`, `etwfe()`, `betwfe()`, and `twfeCovs()`.

# Multi-estimator factor-covariate regression suite (#495).
skip_on_cran()

.make_factor_panel_589 <- function(seed = 589L, N = 90L) {
	set.seed(seed)
	coefs <- genCoefs(G = 3, T = 5, density = 0.5, eff_size = 1, d = 1)
	sim <- simulateData(
		coefs,
		N = N,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	pd <- sim$pdata
	units <- unique(pd$unit)
	u_reg <- setNames(
		sample(c("B", "C", "D"), length(units), replace = TRUE),
		units
	)
	pd$region <- factor(u_reg[pd$unit], levels = c("A", "B", "C", "D"))
	pd
}

.fit_estimator_589 <- function(fn, pdata, covs = c("cov1", "region"), ...) {
	fn(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = covs,
		response = "y",
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		verbose = FALSE,
		...
	)
}

test_that("processFactors drops unused levels and selects the first present level as baseline", {
	df_unused_first <- data.frame(
		y = 1:5,
		region = factor(
			c("B", "C", "B", "D", "C"),
			levels = c("A", "B", "C", "D")
		),
		x1 = c(1.5, 2.5, 3.5, 4.5, 5.5)
	)
	df_clean <- df_unused_first
	df_clean$region <- droplevels(df_clean$region)

	res_unused <- processFactors(df_unused_first, c("region", "x1"))
	res_clean <- processFactors(df_clean, c("region", "x1"))

	expect_identical(res_unused$covs, c("region_C", "region_D", "x1"))
	expect_identical(res_unused, res_clean)
	expect_false("region" %in% names(res_unused$pdata))
	expect_false("region_A" %in% names(res_unused$pdata))
	expect_false("region_B" %in% names(res_unused$pdata))

	# Unused middle and trailing levels, ordered factors, and special characters.
	df_mixed <- data.frame(
		y = 1:4,
		ord = ordered(
			c("mid-1", "high 2", "mid-1", "high 2"),
			levels = c("unused0", "mid-1", "unused_mid", "high 2", "unused_end")
		)
	)
	res_mixed <- processFactors(df_mixed, "ord")
	expect_identical(res_mixed$covs, "ord_high 2")
	expect_identical(res_mixed$pdata[["ord_high 2"]], c(0, 1, 0, 1))
})

test_that("processFactors preserves rows with true NA values and encodes explicit NA levels", {
	# True missing values stay NA_real_ in every indicator column without dropping rows.
	df_na <- data.frame(
		y = 1:5,
		region = factor(
			c("B", "C", NA, "D", "B"),
			levels = c("A", "B", "C", "D")
		)
	)
	res_na <- processFactors(df_na, "region")
	expect_identical(nrow(res_na$pdata), nrow(df_na))
	expect_identical(res_na$covs, c("region_C", "region_D"))
	expect_identical(res_na$pdata$region_C, c(0, 1, NA_real_, 0, 0))
	expect_identical(res_na$pdata$region_D, c(0, 0, NA_real_, 1, 0))

	# Explicit NA level (exclude = NULL / addNA), combined with an unused first level.
	f_excl <- factor(
		c("B", "C", NA, "B", NA),
		levels = c("A", "B", "C", NA),
		exclude = NULL
	)
	df_excl <- data.frame(y = 1:5, region = f_excl)
	res_excl <- processFactors(df_excl, "region")

	f_dropped <- droplevels(f_excl)
	mm <- stats::model.matrix(~ f_dropped - 1)[, -1, drop = FALSE]
	mm_expected <- matrix(
		as.numeric(mm),
		nrow = nrow(mm),
		ncol = ncol(mm),
		dimnames = list(
			NULL,
			paste("region", levels(f_dropped)[-1], sep = "_")
		)
	)

	expect_identical(res_excl$covs, c("region_C", "region_NA"))
	expect_false(anyNA(res_excl$pdata[, res_excl$covs, drop = FALSE]))
	expect_identical(
		as.matrix(res_excl$pdata[, res_excl$covs, drop = FALSE]),
		mm_expected
	)

	# End-to-end fetwfe() with an explicit NA level (addNA) and unused first level.
	pd <- .make_factor_panel_589()
	units <- unique(pd$unit)
	u_vals <- setNames(
		sample(c("B", "C", NA_character_), length(units), replace = TRUE),
		units
	)
	pd$region <- factor(
		u_vals[pd$unit],
		levels = c("A", "B", "C", NA),
		exclude = NULL
	)
	fit_excl <- .fit_estimator_589(fetwfe, pd)
	expect_identical(fit_excl$d, 3L)
	expect_true(is.finite(fit_excl$att_hat))
})

test_that("processFactors handles 1-level and 0-level (all-NA) factors cleanly", {
	df_one <- data.frame(
		y = 1:4,
		g = factor(c("B", NA, "B", "B"), levels = c("A", "B", "C"))
	)
	res_one <- processFactors(df_one, "g")
	expect_identical(nrow(res_one$pdata), 4L)
	expect_identical(res_one$covs, "g_B")
	expect_identical(res_one$pdata$g_B, c(1, NA_real_, 1, 1))

	df_one_complete <- data.frame(
		y = 1:3,
		g = factor(c("B", "B", "B"), levels = c("A", "B"))
	)
	res_one_complete <- processFactors(df_one_complete, "g")
	expect_identical(res_one_complete$covs, "g_B")
	expect_identical(res_one_complete$pdata$g_B, c(1, 1, 1))

	df_zero <- data.frame(
		y = 1:3,
		g = factor(c(NA, NA, NA), levels = c("A", "B"))
	)
	res_zero <- processFactors(df_zero, "g")
	expect_identical(nrow(res_zero$pdata), 3L)
	expect_identical(res_zero$covs, "g")
	expect_identical(res_zero$pdata$g, rep(NA_real_, 3L))
})

test_that("unused first factor level matches droplevels() across all four estimators", {
	pd <- .make_factor_panel_589()
	pd_clean <- pd
	pd_clean$region <- droplevels(pd_clean$region)

	estimators <- list(
		fetwfe = fetwfe,
		etwfe = etwfe,
		betwfe = betwfe,
		twfeCovs = twfeCovs
	)

	# Independent numeric-indicator reference (bypasses processFactors()).
	pd_manual <- pd
	pd_manual$region_C <- as.numeric(pd$region == "C")
	pd_manual$region_D <- as.numeric(pd$region == "D")
	pd_manual$region <- NULL

	for (nm in names(estimators)) {
		fn <- estimators[[nm]]
		fit_unused <- .fit_estimator_589(fn, pd)
		fit_clean <- .fit_estimator_589(fn, pd_clean)
		fit_manual <- .fit_estimator_589(
			fn,
			pd_manual,
			covs = c("cov1", "region_C", "region_D")
		)

		expect_identical(fit_unused$d, fit_clean$d, info = nm)
		expect_identical(fit_unused$d, 3L, info = nm)
		expect_true(is.finite(fit_unused$att_se), info = nm)
		expect_equal(
			fit_unused$att_hat,
			fit_clean$att_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_unused$att_se,
			fit_clean$att_se,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_unused$catt_hats,
			fit_clean$catt_hats,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_unused$beta_hat,
			fit_clean$beta_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_unused$beta_hat,
			fit_manual$beta_hat,
			tolerance = 1e-8,
			info = paste(nm, "manual")
		)
		expect_equal(
			fit_unused$att_hat,
			fit_manual$att_hat,
			tolerance = 1e-8,
			info = paste(nm, "manual")
		)
		expect_equal(
			fit_unused$att_se,
			fit_manual$att_se,
			tolerance = 1e-8,
			info = paste(nm, "manual")
		)
	}

	# Formula covariate interface matches character-vector call.
	fit_char <- .fit_estimator_589(fetwfe, pd, covs = c("cov1", "region"))
	fit_form <- .fit_estimator_589(fetwfe, pd, covs = ~ cov1 + region)
	expect_identical(fit_form$d, fit_char$d)
	expect_equal(fit_form$att_hat, fit_char$att_hat, tolerance = 1e-8)
	expect_equal(fit_form$att_se, fit_char$att_se, tolerance = 1e-8)
})

test_that("attgtToFetwfeDf output with unused first factor level fits cleanly without droplevels()", {
	pd <- .make_factor_panel_589()
	first_time <- min(pd$time)

	# Build a did::att_gt()-style dataset with first-period-treated units holding level "A".
	units <- unique(pd$unit)
	g_by_unit <- vapply(
		units,
		function(u) {
			rows <- pd$unit == u & pd$treatment == 1L
			if (any(rows)) min(pd$time[rows]) else 0L
		},
		integer(1)
	)
	never_units <- units[g_by_unit == 0L]
	early_units <- never_units[1:4]
	g_by_unit[early_units] <- first_time

	attgt_df <- data.frame(
		id = pd$unit,
		period = pd$time,
		g = unname(g_by_unit[pd$unit]),
		y = pd$y,
		cov1 = pd$cov1,
		region = pd$region,
		stringsAsFactors = FALSE
	)
	attgt_df$region[attgt_df$id %in% early_units] <- "A"

	conv <- attgtToFetwfeDf(
		data = attgt_df,
		yname = "y",
		tname = "period",
		idname = "id",
		gname = "g",
		covars = c("cov1", "region"),
		drop_first_period_treated = TRUE
	)
	# Converter leaves factor metadata unchanged so "A" remains an unused first level.
	expect_identical(levels(conv$region), c("A", "B", "C", "D"))
	expect_identical(sum(conv$region == "A"), 0L)

	conv_clean <- conv
	conv_clean$region <- droplevels(conv_clean$region)

	for (fn in list(fetwfe, etwfe)) {
		fit_conv <- fn(
			pdata = conv,
			time_var = "time_var",
			unit_var = "unit_var",
			treatment = "treatment",
			covs = c("cov1", "region"),
			response = "response",
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			verbose = FALSE
		)
		fit_clean <- fn(
			pdata = conv_clean,
			time_var = "time_var",
			unit_var = "unit_var",
			treatment = "treatment",
			covs = c("cov1", "region"),
			response = "response",
			sig_eps_sq = 0.5,
			sig_eps_c_sq = 0.5,
			verbose = FALSE
		)
		expect_identical(fit_conv$d, fit_clean$d)
		expect_equal(fit_conv$att_hat, fit_clean$att_hat, tolerance = 1e-8)
		expect_equal(fit_conv$att_se, fit_clean$att_se, tolerance = 1e-8)
	}
})

test_that("first level present only in first-period-treated units matches pre-filtered fit across all four estimators", {
	pd <- .make_factor_panel_589()
	units <- unique(pd$unit)
	never_units <- units[vapply(
		units,
		function(u) all(pd$treatment[pd$unit == u] == 0L),
		logical(1)
	)]
	early_units <- never_units[1:4]

	# Mark early_units as treated in all periods and assign them level "A".
	pd_early <- pd
	pd_early$treatment[pd_early$unit %in% early_units] <- 1L
	pd_early$region[pd_early$unit %in% early_units] <- "A"

	# Confirm "A" is present in the raw input before idCohorts() removes early_units.
	expect_identical(levels(droplevels(pd_early$region)), c("A", "B", "C", "D"))

	pd_clean <- pd_early[!(pd_early$unit %in% early_units), , drop = FALSE]
	pd_clean$region <- droplevels(pd_clean$region)

	estimators <- list(
		fetwfe = fetwfe,
		etwfe = etwfe,
		betwfe = betwfe,
		twfeCovs = twfeCovs
	)

	for (nm in names(estimators)) {
		fn <- estimators[[nm]]
		expect_warning(
			fit_early <- .fit_estimator_589(fn, pd_early),
			"4 units were removed because they were treated in the first time period",
			fixed = TRUE
		)
		fit_clean <- .fit_estimator_589(fn, pd_clean)

		expect_identical(fit_early$d, fit_clean$d, info = nm)
		expect_identical(fit_early$d, 3L, info = nm)
		expect_equal(
			fit_early$att_hat,
			fit_clean$att_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_early$att_se,
			fit_clean$att_se,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_early$beta_hat,
			fit_clean$beta_hat,
			tolerance = 1e-8,
			info = nm
		)
	}
})

test_that("time-varying factor whose first level appears only in later periods matches period-1 droplevels() fit", {
	pd <- .make_factor_panel_589()
	first_time <- min(pd$time)
	target_unit <- unique(pd$unit)[1L]

	pd_tv <- pd
	pd_tv$region[pd_tv$unit == target_unit & pd_tv$time > first_time] <- "A"

	# Level "A" is present across all rows but absent in period 1.
	expect_identical(levels(droplevels(pd_tv$region)), c("A", "B", "C", "D"))

	pd_clean <- pd
	pd_clean$region <- droplevels(pd_clean$region)

	for (nm in c("fetwfe", "etwfe")) {
		fn <- get(nm)
		fit_tv <- .fit_estimator_589(fn, pd_tv)
		fit_clean <- .fit_estimator_589(fn, pd_clean)

		expect_identical(fit_tv$d, fit_clean$d, info = nm)
		expect_identical(fit_tv$d, 3L, info = nm)
		expect_true(is.finite(fit_tv$att_se), info = nm)
		expect_equal(
			fit_tv$att_hat,
			fit_clean$att_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_tv$att_se,
			fit_clean$att_se,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_tv$beta_hat,
			fit_clean$beta_hat,
			tolerance = 1e-8,
			info = nm
		)
	}
})

test_that("NA values in factor covariates follow the first-period covariate rule across all four estimators", {
	pd <- .make_factor_panel_589()
	pd$region <- droplevels(pd$region)
	first_time <- min(pd$time)
	target_unit <- unique(pd$unit)[1L]

	estimators <- list(
		fetwfe = fetwfe,
		etwfe = etwfe,
		betwfe = betwfe,
		twfeCovs = twfeCovs
	)

	# 1. Later-period NA on a retained unit is ignored without warning.
	pd_late_na <- pd
	pd_late_na$region[
		pd_late_na$unit == target_unit & pd_late_na$time > first_time
	] <- NA

	for (nm in names(estimators)) {
		fn <- estimators[[nm]]
		fit_clean <- .fit_estimator_589(fn, pd)
		fit_late <- expect_no_warning(.fit_estimator_589(fn, pd_late_na))
		expect_identical(fit_late$d, fit_clean$d, info = nm)
		expect_equal(
			fit_late$att_hat,
			fit_clean$att_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_late$att_se,
			fit_clean$att_se,
			tolerance = 1e-8,
			info = nm
		)
	}

	# 2. First-period NA on a retained unit drops the factor covariate with one warning naming "region".
	pd_first_na <- pd
	pd_first_na$region[
		pd_first_na$unit == target_unit & pd_first_na$time == first_time
	] <- NA

	for (nm in names(estimators)) {
		fn <- estimators[[nm]]
		fit_cov1 <- .fit_estimator_589(fn, pd, covs = "cov1")
		warns <- character(0)
		fit_first <- withCallingHandlers(
			.fit_estimator_589(fn, pd_first_na, covs = c("cov1", "region")),
			warning = function(w) {
				warns <<- c(warns, conditionMessage(w))
				invokeRestart("muffleWarning")
			}
		)
		expect_identical(length(warns), 1L, info = nm)
		expect_true(
			grepl(
				"1 covariate(s) were removed because they contained missing values in the first time period",
				warns,
				fixed = TRUE
			),
			info = nm
		)
		expect_true(grepl("region", warns, fixed = TRUE), info = nm)
		expect_false(grepl("region_", warns, fixed = TRUE), info = nm)
		expect_identical(fit_first$d, 1L, info = nm)
		expect_equal(
			fit_first$att_hat,
			fit_cov1$att_hat,
			tolerance = 1e-8,
			info = nm
		)
		expect_equal(
			fit_first$att_se,
			fit_cov1$att_se,
			tolerance = 1e-8,
			info = nm
		)
	}

	# 3. First-period NA when the factor is the only covariate, and all-NA factor.
	fit_nocov <- .fit_estimator_589(fetwfe, pd, covs = c())
	expect_warning(
		fit_only_na <- .fit_estimator_589(fetwfe, pd_first_na, covs = "region"),
		"All covariates were removed due to missing values in the first period",
		fixed = TRUE
	)
	expect_identical(fit_only_na$d, 0L)
	expect_equal(fit_only_na$att_hat, fit_nocov$att_hat, tolerance = 1e-8)

	pd_all_na <- pd
	pd_all_na$region <- factor(
		rep(NA_character_, nrow(pd)),
		levels = c("A", "B", "C")
	)
	expect_warning(
		fit_all_na <- .fit_estimator_589(fetwfe, pd_all_na, covs = "region"),
		"All covariates were removed due to missing values in the first period",
		fixed = TRUE
	)
	expect_identical(fit_all_na$d, 0L)
	expect_equal(fit_all_na$att_hat, fit_nocov$att_hat, tolerance = 1e-8)

	# 4. First-period NA exclusively on a first-period-treated unit is ignored after idCohorts().
	units <- unique(pd$unit)
	never_units <- units[vapply(
		units,
		function(u) all(pd$treatment[pd$unit == u] == 0L),
		logical(1)
	)]
	early_unit <- never_units[1L]

	pd_early_na <- pd
	pd_early_na$treatment[pd_early_na$unit == early_unit] <- 1L
	pd_early_na$region[
		pd_early_na$unit == early_unit & pd_early_na$time == first_time
	] <- NA

	pd_without_early <- pd[pd$unit != early_unit, , drop = FALSE]
	fit_clean_early <- .fit_estimator_589(fetwfe, pd_without_early)
	early_na_warns <- character(0)
	fit_early_na <- withCallingHandlers(
		.fit_estimator_589(fetwfe, pd_early_na),
		warning = function(w) {
			early_na_warns <<- c(early_na_warns, conditionMessage(w))
			invokeRestart("muffleWarning")
		}
	)
	expect_identical(length(early_na_warns), 1L)
	expect_true(grepl(
		"1 units were removed because they were treated in the first time period",
		early_na_warns,
		fixed = TRUE
	))
	expect_false(grepl("covariate", early_na_warns, fixed = TRUE))
	expect_identical(fit_early_na$d, fit_clean_early$d)
	expect_equal(
		fit_early_na$att_hat,
		fit_clean_early$att_hat,
		tolerance = 1e-8
	)
})

test_that("factor collapsing to a single level in period 1 is dropped cleanly as constant", {
	pd <- .make_factor_panel_589()
	units <- unique(pd$unit)
	never_units <- units[vapply(
		units,
		function(u) all(pd$treatment[pd$unit == u] == 0L),
		logical(1)
	)]
	early_units <- never_units[1:3]

	# Case 1: Level "A" appears only on first-period-treated units; retained units all have "B".
	pd_const <- pd
	pd_const$treatment[pd_const$unit %in% early_units] <- 1L
	pd_const$region <- factor(
		ifelse(pd_const$unit %in% early_units, "A", "B"),
		levels = c("A", "B")
	)

	pd_nocov <- pd_const[!(pd_const$unit %in% early_units), , drop = FALSE]
	fit_ref <- .fit_estimator_589(fetwfe, pd_nocov, covs = "cov1")

	warns <- character(0)
	fit_const <- withCallingHandlers(
		.fit_estimator_589(fetwfe, pd_const, covs = c("cov1", "region")),
		warning = function(w) {
			warns <<- c(warns, conditionMessage(w))
			invokeRestart("muffleWarning")
		}
	)
	expect_identical(length(warns), 2L)
	expect_true(grepl(
		"3 units were removed because they were treated in the first time period",
		warns[1L],
		fixed = TRUE
	))
	expect_true(grepl(
		"1 covariate(s) were removed because all units had the same first-period value",
		warns[2L],
		fixed = TRUE
	))
	expect_true(grepl("region", warns[2L], fixed = TRUE))
	expect_false(grepl("region_", warns[2L], fixed = TRUE))
	expect_identical(fit_const$d, 1L)
	expect_equal(fit_const$att_hat, fit_ref$att_hat, tolerance = 1e-8)
	expect_equal(fit_const$att_se, fit_ref$att_se, tolerance = 1e-8)

	# Case 2: All retained units share a single level with no first-period-treated units.
	pd_all_b <- pd
	pd_all_b$region <- factor(rep("B", nrow(pd)), levels = c("A", "B"))
	fit_ref_all_b <- .fit_estimator_589(fetwfe, pd_all_b, covs = "cov1")

	warns_all_b <- character(0)
	fit_all_b <- withCallingHandlers(
		.fit_estimator_589(fetwfe, pd_all_b, covs = c("cov1", "region")),
		warning = function(w) {
			warns_all_b <<- c(warns_all_b, conditionMessage(w))
			invokeRestart("muffleWarning")
		}
	)
	expect_identical(length(warns_all_b), 1L)
	expect_true(grepl(
		"1 covariate(s) were removed because all units had the same first-period value",
		warns_all_b,
		fixed = TRUE
	))
	expect_true(grepl("region", warns_all_b, fixed = TRUE))
	expect_false(grepl("region_", warns_all_b, fixed = TRUE))
	expect_identical(fit_all_b$d, 1L)
	expect_equal(fit_all_b$att_hat, fit_ref_all_b$att_hat, tolerance = 1e-8)
})

test_that("broom::augment() matches droplevels() fit and preserves factor levels and row-order invariance", {
	skip_if_not_installed("broom")

	pd <- .make_factor_panel_589()
	pd_clean <- pd
	pd_clean$region <- droplevels(pd_clean$region)

	fit_unused <- .fit_estimator_589(fetwfe, pd)
	fit_clean <- .fit_estimator_589(fetwfe, pd_clean)

	aug_unused <- broom::augment(fit_unused, data = pd)
	aug_clean <- broom::augment(fit_clean, data = pd_clean)

	expect_equal(aug_unused$.fitted, aug_clean$.fitted, tolerance = 1e-8)
	expect_equal(aug_unused$.resid, aug_clean$.resid, tolerance = 1e-8)
	expect_identical(nrow(aug_unused), nrow(pd))
	expect_s3_class(aug_unused$region, "factor")
	expect_identical(levels(aug_unused$region), levels(pd$region))

	set.seed(5890L)
	shuf_idx <- sample(nrow(pd))
	aug_shuf <- broom::augment(fit_unused, data = pd[shuf_idx, ])
	key_orig <- paste(aug_unused$unit, aug_unused$time, sep = "_")
	key_shuf <- paste(aug_shuf$unit, aug_shuf$time, sep = "_")
	m <- match(key_orig, key_shuf)
	expect_equal(aug_unused$.fitted, aug_shuf$.fitted[m], tolerance = 1e-8)
	expect_equal(aug_unused$.resid, aug_shuf$.resid[m], tolerance = 1e-8)
})
