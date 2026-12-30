# Multiplier-bootstrap simultaneousCIs() for fixed-p regression-channel
# families (cohort, all_post_treatment, custom) and event_study smoke check.

skip_on_cran()

.boot_fit <- function(
	se_type = "cluster",
	G = 3,
	T = 5,
	d = 2,
	N = 150,
	seed = 1
) {
	coefs <- genCoefs(
		G = G,
		T = T,
		d = d,
		density = 0.6,
		eff_size = 1.5,
		seed = seed
	)
	dat <- simulateData(
		coefs,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
	dat$indep_counts <- NA
	fetwfeWithSimulatedData(dat, q = 0.5, se_type = se_type)
}

.se_from <- function(sc) {
	(sc$ci$pointwise_ci_high - sc$ci$estimate) / sc$pointwise_critical_value
}

test_that("bootstrap per-effect SEs match the analytic cluster SEs to machine precision (the anchor)", {
	fit <- .boot_fit(se_type = "cluster")
	an <- simultaneousCIs(fit, family = "cohort", method = "analytic")
	bo <- simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	# crossprod(F)/n^2 = cluster Sigma / cadjust; bootstrap SEs multiply cadjust
	# back and do not depend on the random multipliers.
	expect_equal(.se_from(bo), .se_from(an), tolerance = 1e-9)
})

test_that("bootstrap critical value is close to the analytic qmvnorm one on the cluster fixture", {
	fit <- .boot_fit(se_type = "cluster")
	for (fam in c("cohort", "all_post_treatment")) {
		an <- simultaneousCIs(fit, family = fam, method = "analytic")
		bo <- simultaneousCIs(
			fit,
			family = fam,
			method = "bootstrap",
			B = 5000,
			seed = 1
		)
		expect_lt(abs(bo$critical_value - an$critical_value), 0.12)
	}
})

test_that("bootstrap critical value lies between pointwise and Bonferroni on the cluster fixture", {
	fit <- .boot_fit(se_type = "cluster")
	bo <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 4000,
		seed = 7
	)
	expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
	expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	expect_lt(bo$critical_value, bo$bonferroni_critical_value)
})

test_that("a single non-degenerate effect uses the exact pointwise critical value", {
	fit <- .boot_fit(se_type = "cluster")
	ctr <- matrix(c(1, rep(0, length(fit$treat_inds) - 1L)), nrow = 1)
	bo <- simultaneousCIs(
		fit,
		family = "custom",
		contrasts = ctr,
		method = "bootstrap",
		B = 1000,
		seed = 1
	)
	expect_equal(bo$K, 1L)
	expect_equal(bo$critical_value, stats::qnorm(1 - 0.05 / 2))
})

test_that("bootstrap is deterministic given a seed, and varies without one", {
	fit <- .boot_fit(se_type = "cluster")
	a <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 1000,
		seed = 42
	)
	b <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 1000,
		seed = 42
	)
	expect_equal(a$critical_value, b$critical_value)
	c2 <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 1000,
		seed = 99
	)
	expect_false(isTRUE(all.equal(a$critical_value, c2$critical_value)))
})

test_that("seed is restored: a seeded bootstrap does not perturb the ambient RNG stream", {
	fit <- .boot_fit(se_type = "cluster")
	set.seed(123)
	before <- stats::runif(1)
	set.seed(123)
	invisible(simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 500,
		seed = 7
	))
	after <- stats::runif(1)
	expect_identical(before, after)
})

test_that("mammen multipliers produce a critical value between pointwise and Bonferroni on the cluster fixture", {
	fit <- .boot_fit(se_type = "cluster")
	bo <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 4000,
		seed = 1,
		multiplier = "mammen"
	)
	expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
	expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
})

test_that("method = 'analytic' is the default and matches omitting it", {
	fit <- .boot_fit(se_type = "cluster")
	expect_equal(
		simultaneousCIs(fit, family = "cohort"),
		simultaneousCIs(fit, family = "cohort", method = "analytic")
	)
	bo <- simultaneousCIs(
		fit,
		family = "cohort",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_true(all(c("method", "B", "seed", "multiplier") %in% names(bo)))
	expect_identical(bo$method, "bootstrap")
})

test_that("event_study is supported by the bootstrap method (#142 Phase 3)", {
	fit <- .boot_fit(se_type = "cluster")
	bo <- simultaneousCIs(
		fit,
		family = "event_study",
		method = "bootstrap",
		B = 500,
		seed = 1
	)
	expect_s3_class(bo, "simultaneous_cis")
	expect_identical(bo$family, "event_study")
	expect_identical(bo$regime, "fixed-p")
	expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
	expect_s3_class(
		simultaneousCIs(fit, family = "event_study", method = "analytic"),
		"simultaneous_cis"
	)
})

test_that("bootstrap validates B and seed", {
	fit <- .boot_fit(se_type = "cluster")
	expect_error(
		simultaneousCIs(fit, family = "cohort", method = "bootstrap", B = 0),
		"B"
	)
	expect_error(
		simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			seed = c(1, 2)
		),
		"seed"
	)
})

test_that("adjusted p-values are the dual of the simultaneous band (both sides)", {
	# Weak/sparse DGP so all_post_treatment has rejected and non-rejected cells,
	# exercising both directions of the iff (strong effects reject every cell).
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 0.4,
		seed = 13
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 13
	)
	dat$indep_counts <- NA
	fit <- fetwfeWithSimulatedData(dat, q = 0.5, se_type = "cluster")
	bo <- simultaneousCIs(
		fit,
		family = "all_post_treatment",
		method = "bootstrap",
		B = 4000,
		seed = 3
	)
	excludes_zero <- bo$ci$simultaneous_ci_low > 0 |
		bo$ci$simultaneous_ci_high < 0
	nd <- !is.na(bo$adjusted_p_values)
	# Without cells on both sides of alpha, one direction is vacuous (#503).
	expect_true(any(bo$adjusted_p_values[nd] < bo$alpha))
	expect_true(any(bo$adjusted_p_values[nd] > bo$alpha))
	expect_equal(excludes_zero[nd], (bo$adjusted_p_values < bo$alpha)[nd])
})

test_that("the bootstrap method works for the non-FETWFE estimators (etwfe, betwfe)", {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.6,
		eff_size = 1.5,
		seed = 1
	)
	dat <- simulateData(
		coefs,
		N = 150,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	dat$indep_counts <- NA
	for (fit in list(
		etwfeWithSimulatedData(dat),
		betwfeWithSimulatedData(dat)
	)) {
		bo <- simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 1000,
			seed = 1
		)
		expect_s3_class(bo, "simultaneous_cis")
		expect_true(all(is.finite(bo$ci$simultaneous_ci_low)))
		expect_gte(bo$critical_value, bo$pointwise_critical_value - 1e-8)
		expect_lte(bo$critical_value, bo$bonferroni_critical_value + 1e-8)
	}
})

test_that(".simultaneous_bootstrap_crit handles degenerate / single-effect F without warnings", {
	F0 <- matrix(0, 60, 3)
	expect_no_warning(
		r0 <- .simultaneous_bootstrap_crit(
			F0,
			n = 240,
			alpha = 0.05,
			B = 100,
			var_ref = 1 / 240,
			w2 = rep(1, 3),
			multiplier = "rademacher",
			seed = 1
		)
	)
	expect_equal(r0$crit, stats::qnorm(1 - 0.05 / 2))
	expect_null(r0$boot_max)
	set.seed(1)
	F1 <- cbind(stats::rnorm(60), 0, 0)
	expect_no_warning(
		r1 <- .simultaneous_bootstrap_crit(
			F1,
			n = 240,
			alpha = 0.05,
			B = 100,
			var_ref = 1 / 240,
			w2 = rep(1, 3)
		)
	)
	expect_equal(r1$crit, stats::qnorm(1 - 0.05 / 2))
})

test_that("bootstrap simultaneous bands attain near-nominal family-wise coverage", {
	skip_on_cran()
	# Generous finite-N sanity floor (nominal 0.95).
	G <- 2L
	T <- 4L
	nsim <- 40L
	coefs <- genCoefs(
		G = G,
		T = T,
		d = 1,
		density = 0.8,
		eff_size = 1.5,
		seed = 1
	)
	num_treats <- getNumTreats(G = G, T = T)
	true_catt <- getActualCohortTes(
		G = G,
		first_inds = getFirstInds(G = G, T = T),
		treat_inds = getTreatInds(
			G = G,
			T = T,
			d = 1L,
			num_treats = num_treats
		),
		coefs = coefs$beta,
		num_treats = num_treats
	)
	covered <- logical(nsim)
	for (s in seq_len(nsim)) {
		dat <- simulateData(
			coefs,
			N = 100,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 100L + s
		)
		dat$indep_counts <- NA
		fit <- suppressWarnings(
			fetwfeWithSimulatedData(dat, q = 0.5, se_type = "cluster")
		)
		bo <- simultaneousCIs(
			fit,
			family = "cohort",
			method = "bootstrap",
			B = 400,
			seed = 1
		)
		covered[s] <- all(
			true_catt >= bo$ci$simultaneous_ci_low &
				true_catt <= bo$ci$simultaneous_ci_high
		)
	}
	expect_gt(mean(covered), 0.80)
})
