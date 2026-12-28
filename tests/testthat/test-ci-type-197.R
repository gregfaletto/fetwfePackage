# Fit-time ci_type wiring, pointwise compatibility, degradation, and tidiers.

skip_on_cran()

# Shared consecutive-cohort panel (R = 4).
make_ci_panel <- function(
	seed = 101,
	R = 4,
	T = 6,
	d = 2,
	N = 200,
	eff_size = 2
) {
	coefs <- genCoefs(
		G = R,
		T = T,
		d = d,
		density = 0.5,
		eff_size = eff_size,
		seed = seed
	)
	simulateData(coefs, N = N, sig_eps_sq = 1, sig_eps_c_sq = 0.5, seed = seed)
}

# Scattered panel (cohorts 3, 5, 6; T = 7) where event time 5 is unreached.
make_scattered_degenerate_panel <- function(n_per = 40, T = 7, seed = 909) {
	set.seed(seed)
	adopt <- c(3L, 5L, 6L, NA_integer_) # NA = never-treated
	rows <- vector("list", 0L)
	uid <- 0L
	for (a in adopt) {
		for (i in seq_len(n_per)) {
			uid <- uid + 1L
			for (t in seq_len(T)) {
				treated <- if (!is.na(a) && t >= a) 1L else 0L
				y <- stats::rnorm(1) + 0.5 * treated + 0.01 * uid
				rows[[length(rows) + 1L]] <- data.frame(
					unit = paste0("u", uid),
					year = t,
					treated = treated,
					y = y,
					stringsAsFactors = FALSE
				)
			}
		}
	}
	do.call(rbind, rows)
}

# Mirrors helper-se-type.R's make_ar1_panel() at R = 4; AR(1) shocks make the
# cluster sandwich differ from default SEs.
make_ci_ar1_panel <- function(seed = 7, N = 150, rho = 0.85, sd_e = 1) {
	set.seed(seed)
	sim_coefs <- genCoefs(G = 4, T = 6, d = 2, density = 0.5, eff_size = 2)
	# Continue the ambient RNG set above.
	sim <- simulateData(
		sim_coefs,
		N = N,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = NA
	)
	pdata <- sim$pdata
	pdata <- pdata[order(pdata$unit, pdata$time), ]
	units <- unique(pdata$unit)
	T_ <- length(unique(pdata$time))
	set.seed(seed + 100)
	for (u in units) {
		idx <- which(pdata$unit == u)
		ar <- numeric(T_)
		ar[1] <- stats::rnorm(1, sd = sd_e / sqrt(1 - rho^2))
		for (t in 2:T_) {
			ar[t] <- rho * ar[t - 1] + stats::rnorm(1, sd = sd_e)
		}
		pdata[idx, sim$response] <- pdata[idx, sim$response] + ar
	}
	sim$pdata <- pdata
	sim
}

# Shared checks for simultaneous vs. pointwise refits in the interaction matrix.
expect_simultaneous_matrix_cell <- function(
	fit_s,
	fit_p,
	alpha = 0.05,
	label = ""
) {
	testthat::expect_identical(fit_s$ci_type, "simultaneous")
	testthat::expect_identical(fit_p$ci_type, "pointwise")
	z <- stats::qnorm(1 - alpha / 2)
	cd_s <- fit_s$catt_df
	cd_p <- fit_p$catt_df

	# Finite-SE rows bracket the estimate; degenerate rows are NA or 0.
	fin <- is.finite(cd_s$se) & cd_s$se > 0
	testthat::expect_true(all(
		cd_s$ci_low[fin] <= cd_s$estimate[fin] &
			cd_s$estimate[fin] <= cd_s$ci_high[fin]
	))
	deg <- !fin
	testthat::expect_true(all(
		is.na(cd_s$ci_low[deg]) | cd_s$ci_low[deg] == 0
	))

	testthat::expect_equal(cd_s$se, cd_p$se)

	if (sum(fin) >= 2L) {
		w_s <- (cd_s$ci_high - cd_s$ci_low)[fin]
		w_p <- (cd_p$ci_high - cd_p$ci_low)[fin]
		testthat::expect_true(all(w_s >= w_p - 1e-9))
	}

	if (any(fin)) {
		testthat::expect_equal(
			cd_p$ci_low[fin],
			(cd_p$estimate - z * cd_p$se)[fin],
			tolerance = 1e-12
		)
		testthat::expect_equal(
			cd_p$ci_high[fin],
			(cd_p$estimate + z * cd_p$se)[fin],
			tolerance = 1e-12
		)
	}
	invisible(NULL)
}

test_that("default ci_type is simultaneous and widens the catt_df bounds", {
	sim <- make_ci_panel()
	fit <- fetwfeWithSimulatedData(sim)
	expect_identical(fit$ci_type, "simultaneous")

	z <- stats::qnorm(1 - fit$alpha / 2)
	cd <- fit$catt_df
	# Check strict widening only on finite positive-SE rows.
	fin <- is.finite(cd$se) & cd$se > 0
	expect_gte(sum(fin), 2L)
	pw_low <- cd$estimate - z * cd$se
	pw_high <- cd$estimate + z * cd$se
	sim_width <- (cd$ci_high - cd$ci_low)[fin]
	pw_width <- (pw_high - pw_low)[fin]
	expect_true(all(sim_width > pw_width))

	es <- eventStudy(fit)
	es_fin <- is.finite(es$se) & es$se > 0
	expect_gte(sum(es_fin), 2L)
	es_pw_width <- 2 * z * es$se[es_fin]
	es_sim_width <- (es$ci_high - es$ci_low)[es_fin]
	expect_true(all(es_sim_width > es_pw_width))
})

test_that("ci_type = 'pointwise' reproduces the pre-#197 catt_df bounds", {
	sim <- make_ci_panel()
	fit <- fetwfeWithSimulatedData(sim, ci_type = "pointwise")
	expect_identical(fit$ci_type, "pointwise")

	z <- stats::qnorm(1 - fit$alpha / 2)
	cd <- fit$catt_df
	expect_equal(cd$ci_low, cd$estimate - z * cd$se, tolerance = 1e-12)
	expect_equal(cd$ci_high, cd$estimate + z * cd$se, tolerance = 1e-12)

	es <- eventStudy(fit, ci_type = "pointwise")
	expect_equal(es$ci_low, es$estimate - z * es$se, tolerance = 1e-12)
	expect_equal(es$ci_high, es$estimate + z * es$se, tolerance = 1e-12)
})

test_that("simultaneous bands are strictly wider than pointwise (>= 2 cohorts)", {
	sim <- make_ci_panel(seed = 202, R = 5, T = 6, eff_size = 3)
	fit_s <- fetwfeWithSimulatedData(sim)
	fit_p <- fetwfeWithSimulatedData(sim, ci_type = "pointwise")

	cd_s <- fit_s$catt_df
	cd_p <- fit_p$catt_df
	fin <- is.finite(cd_s$se) & cd_s$se > 0
	expect_gte(sum(fin), 2L)
	w_s <- (cd_s$ci_high - cd_s$ci_low)[fin]
	w_p <- (cd_p$ci_high - cd_p$ci_low)[fin]
	expect_true(all(w_s > w_p))

	es_s <- eventStudy(fit_s)
	es_p <- eventStudy(fit_p)
	es_fin <- is.finite(es_s$se) & es_s$se > 0
	expect_gte(sum(es_fin), 2L)
	ew_s <- (es_s$ci_high - es_s$ci_low)[es_fin]
	ew_p <- (es_p$ci_high - es_p$ci_low)[es_fin]
	expect_true(all(ew_s > ew_p))
})

test_that("ci_low/ci_high/p_value follow ci_type; se/selected/ATT match", {
	sim <- make_ci_panel()
	fit_s <- fetwfeWithSimulatedData(sim)
	fit_p <- fetwfeWithSimulatedData(sim, ci_type = "pointwise")

	expect_equal(fit_s$catt_df$se, fit_p$catt_df$se)
	# Simultaneous p_value is max-T adjusted (see test-maxt-pvalues-200.R).
	finite_p <- is.finite(fit_s$catt_df$p_value) &
		is.finite(fit_p$catt_df$p_value)
	expect_gte(sum(finite_p), 2L)
	pw <- fit_p$catt_df$p_value[finite_p]
	m <- sum(is.finite(fit_s$catt_df$p_value))
	expect_true(all(fit_s$catt_df$p_value[finite_p] >= pw * (1 - 1e-6)))
	expect_true(all(
		fit_s$catt_df$p_value[finite_p] <= pmin(1, m * pw) * (1 + 1e-6)
	))
	expect_identical(fit_s$catt_df$selected, fit_p$catt_df$selected)
	expect_equal(fit_s$catt_df$estimate, fit_p$catt_df$estimate)

	expect_equal(fit_s$att_hat, fit_p$att_hat)
	expect_equal(fit_s$att_se, fit_p$att_se)
	expect_equal(fit_s$att_p_value, fit_p$att_p_value)

	es_s <- eventStudy(fit_s)
	es_p <- eventStudy(fit_p)
	expect_equal(es_s$se, es_p$se)
	expect_equal(es_s$estimate, es_p$estimate)
})

test_that("catt_df fit-time bounds are wired to the #192 cohort worker (row-aligned)", {
	sim <- make_ci_panel()
	fit <- fetwfeWithSimulatedData(sim)
	sci <- simultaneousCIs(fit, family = "cohort")
	expect_equal(fit$catt_df$ci_low, sci$ci$simultaneous_ci_low)
	expect_equal(fit$catt_df$ci_high, sci$ci$simultaneous_ci_high)
	expect_equal(nrow(sci$ci), nrow(fit$catt_df))
})

test_that("eventStudy fit-time bounds are wired to the #192 event-study worker (row-aligned)", {
	sim <- make_ci_panel()
	fit <- fetwfeWithSimulatedData(sim)
	es <- eventStudy(fit)
	sci <- simultaneousCIs(fit, family = "event_study")
	fin <- is.finite(es$se)
	expect_equal(es$ci_low[fin], sci$ci$simultaneous_ci_low[fin])
	expect_equal(es$ci_high[fin], sci$ci$simultaneous_ci_high[fin])
})

test_that("ci_type = 'simultaneous' degrades gracefully when calc_ses = FALSE (q = 1)", {
	sim <- make_ci_panel()
	fit <- expect_no_error(fetwfeWithSimulatedData(sim, q = 1))
	expect_identical(fit$ci_type, "simultaneous")
	expect_false(isTRUE(fit$calc_ses))
	expect_true(all(is.na(fit$catt_df$ci_low)))
	expect_true(all(is.na(fit$catt_df$ci_high)))
	es <- expect_no_error(eventStudy(fit))
	expect_true(all(is.na(es$ci_low)))
	expect_true(all(is.na(es$ci_high)))
})

test_that("K = 1 family: simultaneous bound equals pointwise (direct unit test)", {
	sim <- make_ci_panel(R = 4, T = 6, eff_size = 2)
	fit <- etwfeWithSimulatedData(sim)
	band_full <- fetwfe:::.apply_simultaneous_catt_band(
		fit,
		alpha = fit$alpha,
		has_valid_ses = fit$calc_ses
	)
	expect_false(is.null(band_full))

	# Direct K = 1 custom contrast exercises the worker's K = 1 branch.
	one_cohort <- matrix(0, nrow = 1L, ncol = length(fit$treat_inds))
	one_cohort[1, 1] <- 1
	sci1 <- fetwfe:::.simultaneous_cis_impl(
		x = fit,
		family = "custom",
		alpha = fit$alpha,
		contrasts = one_cohort,
		has_valid_ses = TRUE
	)
	expect_identical(sci1$K, 1L)
	expect_equal(sci1$critical_value, sci1$pointwise_critical_value)
	expect_equal(sci1$ci$simultaneous_ci_low, sci1$ci$pointwise_ci_low)
	expect_equal(sci1$ci$simultaneous_ci_high, sci1$ci$pointwise_ci_high)
})

test_that("validators accept both ci_type values; C9 / C10 catch violations", {
	sim <- make_ci_panel()
	fit_s <- fetwfeWithSimulatedData(sim)
	fit_p <- fetwfeWithSimulatedData(sim, ci_type = "pointwise")
	expect_silent(fetwfe:::.validate_fetwfe(fit_s))
	expect_silent(fetwfe:::.validate_fetwfe(fit_p))

	bad9 <- fit_s
	bad9$ci_type <- "bogus"
	expect_error(fetwfe:::.validate_fetwfe(bad9), "C9")

	cd <- fit_s$catt_df
	fin <- is.finite(cd$se) & cd$se > 0
	skip_if_not(sum(fin) >= 2L, "fixture lacks >= 2 non-degenerate cohorts")
	bad10 <- fit_s
	cd10 <- bad10$catt_df
	# Narrow below pointwise width to trigger C10.
	cd10$ci_low <- cd10$estimate - 0.5 * cd10$se
	cd10$ci_high <- cd10$estimate + 0.5 * cd10$se
	bad10$catt_df <- cd10
	expect_error(fetwfe:::.validate_fetwfe(bad10), "C10")
})

test_that("ci_type works across etwfe / betwfe / twfeCovs", {
	sim <- make_ci_panel()
	z <- stats::qnorm(1 - 0.05 / 2)

	for (est in c("etwfe", "betwfe", "twfeCovs")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit_s <- suppressWarnings(fn(sim))
		fit_p <- suppressWarnings(fn(sim, ci_type = "pointwise"))
		expect_identical(fit_s$ci_type, "simultaneous")
		expect_identical(fit_p$ci_type, "pointwise")
		cd_p <- fit_p$catt_df
		expect_equal(
			cd_p$ci_low,
			cd_p$estimate - z * cd_p$se,
			tolerance = 1e-12
		)
		expect_equal(fit_s$catt_df$se, fit_p$catt_df$se)
		sci <- simultaneousCIs(fit_s, family = "cohort")
		expect_equal(fit_s$catt_df$ci_low, sci$ci$simultaneous_ci_low)
	}

	fit_b1 <- expect_no_error(betwfeWithSimulatedData(sim, q = 1))
	expect_identical(fit_b1$ci_type, "simultaneous")
	expect_true(all(is.na(fit_b1$catt_df$ci_low)))
})

test_that("eventStudy() keeps the simultaneous band on a panel with an unreached event time", {
	skip_if_not_installed("lme4")
	pdata <- make_scattered_degenerate_panel()
	fit <- etwfe(
		pdata = pdata,
		time_var = "year",
		unit_var = "unit",
		treatment = "treated",
		response = "y",
		verbose = FALSE
	)
	es <- eventStudy(fit)
	pw <- eventStudy(fit, ci_type = "pointwise")
	expect_lt(nrow(es), fit$T - 1L)
	expect_true(attr(es, "band_applied"))
	pos <- is.finite(es$se) & es$se > 0
	expect_gte(sum(pos), 2L)
	expect_true(all(
		es$ci_high[pos] - es$ci_low[pos] > pw$ci_high[pos] - pw$ci_low[pos]
	))
})

test_that("the event-study band keeps NA bounds and p-values where se is NA", {
	local_mocked_bindings(
		.fit_band_for_family = function(...) {
			list(
				ci_low = c(0, -1),
				ci_high = c(0, 1),
				adjusted_p_values = c(0.5, 0.04)
			)
		}
	)
	sb <- fetwfe:::.event_study_simultaneous_bounds(
		NULL,
		alpha = 0.05,
		estimates = c(0, 0.1),
		ses = c(NA_real_, 0.3)
	)
	expect_identical(sb$ci_low, c(NA_real_, -1))
	expect_identical(sb$ci_high, c(NA_real_, 1))
	expect_identical(sb$adjusted_p_values, c(NA_real_, 0.04))
})

test_that("broom tidiers reflect ci_type (Option B pass-through)", {
	skip_if_not_installed("broom")
	sim <- make_ci_panel()
	z <- stats::qnorm(1 - 0.05 / 2)

	fit_s <- fetwfeWithSimulatedData(sim)
	td_s <- broom::tidy(fit_s)
	cohort_rows <- td_s[td_s$term != "ATT", ]
	catt_sorted <- fit_s$catt_df[
		order(
			suppressWarnings(as.numeric(fit_s$catt_df$cohort)),
			fit_s$catt_df$cohort
		),
		,
		drop = FALSE
	]
	expect_equal(cohort_rows$conf.low, catt_sorted$ci_low)
	expect_equal(cohort_rows$conf.high, catt_sorted$ci_high)
	expect_equal(td_s$conf.low[1], fit_s$att_hat - z * fit_s$att_se)
	expect_equal(td_s$conf.high[1], fit_s$att_hat + z * fit_s$att_se)
	es_s <- eventStudy(fit_s)
	tes_s <- broom::tidy(es_s)
	fin <- is.finite(es_s$se)
	expect_equal(tes_s$conf.low[fin], es_s$ci_low[fin])
	expect_equal(tes_s$conf.high[fin], es_s$ci_high[fin])

	fit_p <- fetwfeWithSimulatedData(sim, ci_type = "pointwise")
	td_p <- broom::tidy(fit_p)
	cohort_rows_p <- td_p[td_p$term != "ATT", ]
	catt_p_sorted <- fit_p$catt_df[
		order(
			suppressWarnings(as.numeric(fit_p$catt_df$cohort)),
			fit_p$catt_df$cohort
		),
		,
		drop = FALSE
	]
	expect_equal(
		cohort_rows_p$conf.low,
		catt_p_sorted$estimate - z * catt_p_sorted$se,
		tolerance = 1e-12
	)
	es_p <- eventStudy(fit_p)
	tes_p <- broom::tidy(es_p)
	fin_p <- is.finite(es_p$se)
	expect_equal(
		tes_p$conf.low[fin_p],
		es_p$estimate[fin_p] - z * es_p$se[fin_p],
		tolerance = 1e-12
	)

	cs_s <- cohortStudy(fit_s)
	tcs_s <- broom::tidy(cs_s)
	expect_equal(unname(tcs_s$conf.low), unname(cohort_rows$conf.low))
	cs_p <- cohortStudy(fit_p)
	tcs_p <- broom::tidy(cs_p)
	expect_equal(unname(tcs_p$conf.low), unname(cohort_rows_p$conf.low))
})

test_that("ci_type honors a non-default alpha and suppresses the conservative message", {
	sim <- make_ci_panel()
	fit_90 <- fetwfeWithSimulatedData(sim, alpha = 0.1)
	expect_equal(fit_90$alpha, 0.1)
	cd90 <- fit_90$catt_df
	fin <- is.finite(cd90$se) & cd90$se > 0
	skip_if_not(sum(fin) >= 2L)
	z90 <- stats::qnorm(1 - 0.1 / 2)
	pw90 <- 2 * z90 * cd90$se[fin]
	sim90 <- (cd90$ci_high - cd90$ci_low)[fin]
	expect_true(all(sim90 > pw90))

	fit_95 <- fetwfeWithSimulatedData(sim)
	sim95 <- (fit_95$catt_df$ci_high - fit_95$catt_df$ci_low)[fin]
	expect_true(all(sim95 > sim90))

	# Direct call (without indep_counts) hits the conservative path silently.
	skip_if_not_installed("bacondecomp")
	pdata <- sim$pdata
	expect_silent(
		etwfe(
			pdata = pdata,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			se_type = "conservative",
			verbose = FALSE
		)
	)
})

# Interaction matrix: ci_type crossed with fit-time options.

test_that("ci_type x q = 1: q >= 1 (calc_ses FALSE) degrades to NA bounds (fetwfe/betwfe)", {
	sim <- make_ci_panel()
	for (est in c("fetwfe", "betwfe")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit <- expect_no_error(fn(sim, q = 1))
		expect_identical(fit$ci_type, "simultaneous")
		expect_false(isTRUE(fit$calc_ses))
		expect_true(all(is.na(fit$catt_df$ci_low)))
		expect_true(all(is.na(fit$catt_df$ci_high)))
		validator <- get(
			paste0(".validate_", est),
			envir = asNamespace("fetwfe")
		)
		expect_silent(validator(fit))
	}
	es <- expect_no_error(eventStudy(fetwfeWithSimulatedData(sim, q = 1)))
	expect_true(all(is.na(es$ci_low)))
})

test_that("ci_type x add_ridge = TRUE: band widens and reverts (fetwfe/etwfe/twfeCovs)", {
	sim <- make_ci_panel()
	for (est in c("fetwfe", "etwfe", "twfeCovs")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit_s <- expect_no_error(fn(sim, add_ridge = TRUE))
		fit_p <- fn(sim, add_ridge = TRUE, ci_type = "pointwise")
		expect_simultaneous_matrix_cell(fit_s, fit_p, label = est)
	}
})

test_that("ci_type x se_type = 'cluster': simultaneous band consumes the cluster cov (all estimators)", {
	skip_on_cran()
	mk <- make_ci_ar1_panel()
	z <- stats::qnorm(1 - 0.05 / 2)

	for (est in c("fetwfe", "etwfe", "betwfe", "twfeCovs")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit_s <- expect_no_error(fn(mk, se_type = "cluster"))
		fit_p <- fn(mk, se_type = "cluster", ci_type = "pointwise")
		expect_identical(fit_s$se_type, "cluster")
		expect_simultaneous_matrix_cell(fit_s, fit_p, label = est)

		# AR(1) fixture keeps >= 2 finite-SE cohorts so widening is strict.
		cd_s <- fit_s$catt_df
		cd_p <- fit_p$catt_df
		fin <- is.finite(cd_s$se) & cd_s$se > 0
		expect_gte(sum(fin), 2L)
		w_s <- (cd_s$ci_high - cd_s$ci_low)[fin]
		w_p <- (cd_p$ci_high - cd_p$ci_low)[fin]
		expect_true(all(w_s > w_p))

		sci <- simultaneousCIs(fit_s, family = "cohort")
		expect_equal(cd_s$ci_low, sci$ci$simultaneous_ci_low)
	}

	for (est in c("fetwfe", "etwfe", "betwfe")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit_s <- fn(mk, se_type = "cluster")
		fit_p <- fn(mk, se_type = "cluster", ci_type = "pointwise")
		es_s <- eventStudy(fit_s)
		es_p <- eventStudy(fit_p)
		es_fin <- is.finite(es_s$se) & es_s$se > 0
		# Assert >= 2 finite-SE event times rather than silently skipping.
		expect_gte(sum(es_fin), 2L)
		ew_s <- (es_s$ci_high - es_s$ci_low)[es_fin]
		ew_p <- (es_p$ci_high - es_p$ci_low)[es_fin]
		expect_true(all(ew_s > ew_p))
	}
})

test_that("ci_type x indep_counts: simultaneous band well-formed when indep_counts consumed", {
	sim <- make_ci_panel()
	expect_false(is.null(sim$indep_counts))

	for (est in c("fetwfe", "etwfe", "betwfe", "twfeCovs")) {
		fn <- get(paste0(est, "WithSimulatedData"))
		fit_s <- expect_no_error(suppressWarnings(fn(sim)))
		fit_p <- suppressWarnings(fn(sim, ci_type = "pointwise"))
		expect_true(isTRUE(fit_s$indep_counts_used))
		expect_simultaneous_matrix_cell(fit_s, fit_p, label = est)
	}
})

test_that("ci_type x allow_no_never_treated = TRUE: finalizer handles the auto-truncated degenerate fit", {
	skip_if_not_installed("lme4")
	df_bad <- generate_bad_panel_data(N = 200, T = 10, seed = 123)
	common <- list(
		pdata = df_bad,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		allow_no_never_treated = TRUE,
		verbose = FALSE
	)
	expect_warning(
		fit_s <- do.call(fetwfe, common),
		"auto-truncated"
	)
	expect_warning(
		fit_p <- do.call(fetwfe, c(common, list(ci_type = "pointwise"))),
		"auto-truncated"
	)
	expect_simultaneous_matrix_cell(
		fit_s,
		fit_p,
		label = "allow_no_never_treated"
	)
	# This fixture zeroes every cohort, so degenerate bounds stay 0.
	expect_false(any(is.finite(fit_s$catt_df$se) & fit_s$catt_df$se > 0))
	expect_true(all(fit_s$catt_df$ci_low == 0))
	expect_true(all(fit_s$catt_df$ci_high == 0))
	expect_silent(fetwfe:::.validate_fetwfe(fit_s))
})

test_that("twfeCovs() honors a non-default alpha for the simultaneous band (#204)", {
	sim <- make_ci_panel()

	check_alpha_honored <- function(fit, label) {
		expect_equal(fit$alpha, 0.1, info = label)
		sci10 <- simultaneousCIs(fit, family = "cohort", alpha = 0.1)
		expect_equal(
			fit$catt_df$ci_low,
			sci10$ci$simultaneous_ci_low,
			info = label
		)
		expect_equal(
			fit$catt_df$ci_high,
			sci10$ci$simultaneous_ci_high,
			info = label
		)
		cd <- fit$catt_df
		fin <- is.finite(cd$se) & cd$se > 0
		skip_if_not(sum(fin) >= 2L)
		sci05 <- simultaneousCIs(fit, family = "cohort", alpha = 0.05)
		w10 <- (cd$ci_high - cd$ci_low)[fin]
		w05 <- (sci05$ci$simultaneous_ci_high -
			sci05$ci$simultaneous_ci_low)[fin]
		expect_true(all(w10 < w05), info = label)
		expect_silent(fetwfe:::.validate_twfeCovs(fit))
	}

	fit_w <- twfeCovsWithSimulatedData(sim, alpha = 0.1)
	check_alpha_honored(fit_w, "twfeCovsWithSimulatedData")

	fit_d <- twfeCovs(
		pdata = sim$pdata,
		time_var = sim$time_var,
		unit_var = sim$unit_var,
		treatment = sim$treatment,
		response = sim$response,
		covs = sim$covs,
		sig_eps_sq = sim$sig_eps_sq,
		sig_eps_c_sq = sim$sig_eps_c_sq,
		alpha = 0.1,
		verbose = FALSE
	)
	check_alpha_honored(fit_d, "twfeCovs")
})
