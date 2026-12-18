# Single-treated-cohort (G = 1) support across estimators, fusion, and accessors.

# Simulated G = 1, T = 6 panel (offset 2, num_treats = 5) with known ATT.
.sc112_sim <- function(
	N = 200,
	T = 6,
	d = 2,
	density = 0.5,
	eff_size = 2,
	seed = 20260605
) {
	coefs <- genCoefs(
		G = 1,
		T = T,
		d = d,
		density = density,
		eff_size = eff_size,
		seed = seed
	)
	tes <- getTes(coefs)
	sim <- simulateData(
		coefs,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	list(sim = sim, att_true = tes$att_true)
}

.sc112_fit <- function(sim, estimator = fetwfe, ...) {
	estimator(
		pdata = sim$pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = sim$covs,
		response = "y",
		verbose = FALSE,
		...
	)
}

# Hand-built single-cohort panel adopting at `adopt` with additive effect `tau`.
.sc112_make_panel <- function(
	N = 240,
	T = 6,
	adopt = 3,
	tau = 0,
	frac = 0.5,
	seed = 99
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

# All-treated panel (no never-treated units) with cohort adoption times `adopts`.
.sc112_make_no_nt <- function(N = 200, T = 6, adopts = 2, tau = 0, seed = 7) {
	set.seed(seed)
	units <- sprintf("u%03d", seq_len(N))
	n_cohorts <- length(adopts)
	rows <- do.call(
		rbind,
		lapply(seq_along(units), function(i) {
			u <- units[i]
			a <- adopts[((i - 1L) %% n_cohorts) + 1L]
			cov1 <- rnorm(T)
			cov2 <- stats::runif(T)
			treat <- as.integer(seq_len(T) >= a)
			y <- rnorm(1) +
				rnorm(T) +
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

test_that("fetwfe recovers the known ATT at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res <- .sc112_fit(fx$sim, fetwfe)
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
	expect_true(is.finite(res$att_se))
	expect_gt(res$att_se, 0)
	expect_equal(res$att_hat, fx$att_true, tolerance = 0.3)
})

test_that("etwfe recovers the known ATT at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res <- .sc112_fit(fx$sim, etwfe)
	expect_s3_class(res, "fetwfe_etwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
	expect_equal(res$att_hat, fx$att_true, tolerance = 0.3)
})

test_that("betwfe recovers the known ATT at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res <- .sc112_fit(fx$sim, betwfe)
	expect_s3_class(res, "betwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
	expect_equal(res$att_hat, fx$att_true, tolerance = 0.3)
})

test_that("twfeCovs fits at G = 1 (biased by design, so finiteness only)", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res <- .sc112_fit(fx$sim, twfeCovs)
	expect_s3_class(res, "twfeCovs")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
	expect_true(is.finite(res$att_se))
})

# At G = 1 there is no cross-cohort dimension, so cohort and event_study agree.
test_that("cohort and event_study fusion match at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res_cohort <- .sc112_fit(fx$sim, fetwfe, fusion_structure = "cohort")
	res_es <- .sc112_fit(fx$sim, fetwfe, fusion_structure = "event_study")

	expect_equal(res_cohort$G, 1)
	expect_equal(res_es$G, 1)
	expect_equal(res_cohort$att_hat, res_es$att_hat)
	expect_equal(res_cohort$beta_hat, res_es$beta_hat)
	expect_equal(res_cohort$catt_df$estimate, res_es$catt_df$estimate)
	expect_equal(nrow(res_cohort$catt_df), 1L)
})

test_that("a custom fusion_matrix fits at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	num_treats <- 5L
	D <- diag(num_treats)
	res <- .sc112_fit(fx$sim, fetwfe, fusion_matrix = D)
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
})

# Hand-built offset-3 cohort (genCoefs/simulateData force offset 2).
test_that("a scattered-offset (offset 3) single cohort fits and recovers ATT", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	pdata <- .sc112_make_panel(N = 240, T = 6, adopt = 3, tau = 2, seed = 311)
	res <- fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_true(is.finite(res$att_hat))
	expect_equal(res$att_hat, 2, tolerance = 0.3)
})

# num_treats = 1 fits: T = 2 warns (see test-2x2-support-251.R); late-adopt
# does not.
test_that("T = 2 (num_treats = 1) now fits at G = 1", {
	skip_if_not_installed("lme4")
	pdata <- .sc112_make_panel(N = 60, T = 2, adopt = 2, tau = 0, seed = 12)
	res <- suppressWarnings(fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	))
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_equal(res$T, 2)
	expect_equal(nrow(res$catt_df), 1L)
	expect_true(is.finite(res$att_hat))
})

test_that("a late-adopting single cohort (offset = T, num_treats = 1) now fits", {
	skip_if_not_installed("lme4")
	# Final-period adoption gives num_treats = 1 despite T = 5.
	pdata <- .sc112_make_panel(N = 80, T = 5, adopt = 5, tau = 0, seed = 13)
	res <- fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	)
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_equal(res$T, 5)
	expect_equal(nrow(res$catt_df), 1L)
	expect_true(is.finite(res$att_hat))
})

test_that("no-never-treated single cohort adopting at t = 2 trips the time-period check", {
	# Truncation leaves only t = 1 (one period).
	pdata <- .sc112_make_no_nt(N = 40, T = 6, adopts = 2, seed = 71)
	expect_error(
		suppressWarnings(fetwfe(
			pdata = pdata,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		)),
		"would leave only"
	)
})

test_that("no-never-treated single cohort adopting at t = 3 trips the cohort check", {
	# Truncation keeps t = 1..2 (passes period check) with 0 retained cohorts.
	pdata <- .sc112_make_no_nt(N = 40, T = 6, adopts = 3, seed = 72)
	expect_error(
		suppressWarnings(fetwfe(
			pdata = pdata,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			verbose = FALSE
		)),
		"treated cohort"
	)
})

test_that("two-cohort no-never-treated panel truncating to one cohort fits (G = 1)", {
	skip_if_not_installed("lme4")
	# Truncating at r_max = 5 keeps t = 1..4 and retains only the t = 3 cohort.
	pdata <- .sc112_make_no_nt(
		N = 200,
		T = 6,
		adopts = c(3, 5),
		tau = 2,
		seed = 81
	)
	res <- suppressWarnings(fetwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		covs = c("cov1", "cov2"),
		response = "y",
		verbose = FALSE
	))
	expect_s3_class(res, "fetwfe")
	expect_equal(res$G, 1)
	expect_true(res$T < 6)
	expect_true(is.finite(res$att_hat))
})

test_that("eventStudy, cohortStudy, and simultaneousCIs work at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()
	res <- .sc112_fit(fx$sim, fetwfe)

	es <- eventStudy(res)
	expect_s3_class(es, "eventStudy")
	expect_true(all(es$n_cohorts == 1L))
	expect_true(all(is.finite(es$estimate)))

	cs <- cohortStudy(res)
	expect_s3_class(cs, "cohortStudy")
	expect_equal(nrow(cs), 1L)

	sci_es <- simultaneousCIs(res, family = "event_study")
	expect_s3_class(sci_es, "simultaneous_cis")
	expect_equal(nrow(sci_es$ci), 5L)
	expect_true(all(is.finite(sci_es$ci$simultaneous_ci_low)))
	expect_true(all(is.finite(sci_es$ci$simultaneous_ci_high)))

	sci_cohort <- simultaneousCIs(res, family = "cohort")
	expect_s3_class(sci_cohort, "simultaneous_cis")
	expect_equal(sci_cohort$K, 1L)

	sci_all <- simultaneousCIs(res, family = "all_post_treatment")
	expect_s3_class(sci_all, "simultaneous_cis")
})

test_that("conservative and cluster SE paths work at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()

	res_cons <- .sc112_fit(fx$sim, fetwfe, se_type = "conservative")
	expect_equal(res_cons$G, 1)
	expect_true(is.finite(res_cons$att_se))
	expect_gt(res_cons$att_se, 0)

	res_clus <- .sc112_fit(fx$sim, fetwfe, se_type = "cluster")
	expect_equal(res_clus$G, 1)
	expect_true(is.finite(res_clus$att_se))
	expect_gt(res_clus$att_se, 0)
})

test_that("add_ridge and REML (sig_eps_sq = NA) paths work at G = 1", {
	skip_on_cran()
	skip_if_not_installed("lme4")
	fx <- .sc112_sim()

	# 2x2 add_ridge is covered in test-2x2-support-251.R.
	res_ridge <- .sc112_fit(fx$sim, fetwfe, add_ridge = TRUE)
	expect_equal(res_ridge$G, 1)
	expect_true(is.finite(res_ridge$att_hat))

	res_reml <- .sc112_fit(
		fx$sim,
		fetwfe,
		sig_eps_sq = NA,
		sig_eps_c_sq = NA
	)
	expect_equal(res_reml$G, 1)
	expect_true(is.finite(res_reml$att_hat))
})

test_that("genCoefs and simulateData round-trip at G = 1", {
	coefs <- genCoefs(
		G = 1,
		T = 6,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 4242
	)
	expect_s3_class(coefs, "FETWFE_coefs")
	expect_equal(coefs$G, 1)

	tes <- getTes(coefs)
	expect_length(tes$actual_cohort_tes, 1L)
	expect_equal(tes$att_true, tes$actual_cohort_tes[1])

	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 4242
	)
	expect_equal(sim$G, 1)
	expect_s3_class(sim$pdata, "data.frame")
	treated <- sim$pdata[sim$pdata$treatment == 1L, , drop = FALSE]
	first_treat <- stats::aggregate(time ~ unit, data = treated, FUN = min)
	expect_equal(length(unique(first_treat$time)), 1L)
})
