library(testthat)
library(fetwfe)

# User-supplied fusion_matrix (D_N) overriding fusion_structure for the
# treatment-effect block, including stored d_inv_treat reuse by accessors.

.fm236_sim <- function() {
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.9,
		eff_size = 8,
		seed = 1
	)
	set.seed(101)
	# Explicit seed = 1 governs the draw regardless of set.seed(101) above.
	simulateData(coefs, N = 120, sig_eps_sq = 5, sig_eps_c_sq = 5, seed = 1)
}

.fm236_fit <- function(sim, ...) {
	suppressWarnings(fetwfeWithSimulatedData(
		sim,
		q = 0.5,
		lambda_selection = "bic",
		...
	))
}

# Event-study built-in forward D_N for this fixture's dimensions.
.fm236_event_study_DN <- function(fit) {
	num_treats <- length(fit$treat_inds)
	first_inds <- getFirstInds(fit$G, fit$T)
	solve(fetwfe:::genInvEventStudyFusionTransformMat(
		num_treats,
		first_inds,
		fit$G
	))
}

test_that("fusion_matrix = NULL matches omitting it (cohort + event_study)", {
	skip_on_cran()
	sim <- .fm236_sim()

	fit_co_omit <- .fm236_fit(sim, fusion_structure = "cohort")
	fit_co_null <- .fm236_fit(
		sim,
		fusion_structure = "cohort",
		fusion_matrix = NULL
	)
	expect_equal(fit_co_omit, fit_co_null)

	fit_es_omit <- .fm236_fit(sim, fusion_structure = "event_study")
	fit_es_null <- .fm236_fit(
		sim,
		fusion_structure = "event_study",
		fusion_matrix = NULL
	)
	expect_equal(fit_es_omit, fit_es_null)

	# Keep NULL slots materialized for doc-slot parity.
	expect_true("fusion_matrix" %in% names(fit_co_omit))
	expect_null(fit_co_omit$fusion_matrix)
	expect_true("d_inv_treat" %in% names(fit_co_omit$internal))
	expect_null(fit_co_omit$internal$d_inv_treat)
})

test_that("custom event-study D_N reproduces the event_study fit", {
	skip_on_cran()
	sim <- .fm236_sim()

	fit_es <- .fm236_fit(sim, fusion_structure = "event_study")
	D_N <- .fm236_event_study_DN(fit_es)
	fit_custom <- .fm236_fit(
		sim,
		fusion_structure = "cohort",
		fusion_matrix = D_N
	)

	expect_equal(fit_custom$beta_hat, fit_es$beta_hat, tolerance = 1e-10)
	expect_equal(fit_custom$att_hat, fit_es$att_hat, tolerance = 1e-10)
	expect_equal(fit_custom$att_se, fit_es$att_se, tolerance = 1e-10)
	expect_equal(fit_custom$catt_df, fit_es$catt_df, tolerance = 1e-10)
	expect_equal(fit_custom$catt_ses, fit_es$catt_ses, tolerance = 1e-10)

	# Confirm cohort differs and selected support hits columns where blocks differ.
	fit_co <- .fm236_fit(sim, fusion_structure = "cohort")
	expect_false(isTRUE(all.equal(fit_co$beta_hat, fit_es$beta_hat)))

	num_treats <- length(fit_es$treat_inds)
	first_inds <- getFirstInds(fit_es$G, fit_es$T)
	theta_slopes <- fit_es$internal$theta_hat[2:(fit_es$p + 1)]
	sel_treat <- which(theta_slopes[fit_es$treat_inds] != 0)
	d_co <- fetwfe:::.gen_inv_treat_block(
		num_treats,
		first_inds,
		fit_es$G,
		"cohort"
	)
	d_es <- fetwfe:::.gen_inv_treat_block(
		num_treats,
		first_inds,
		fit_es$G,
		"event_study"
	)
	diff_cols <- which(colSums(abs(d_co - d_es)) > 0)
	expect_gt(length(intersect(sel_treat, diff_cols)), 0)

	# Accessors read x$internal$d_inv_treat.
	es_es <- eventStudy(fit_es)
	es_custom <- eventStudy(fit_custom)
	expect_equal(es_custom$se, es_es$se, tolerance = 1e-10)
	expect_equal(es_custom$ci_low, es_es$ci_low, tolerance = 1e-10)
	expect_equal(es_custom$ci_high, es_es$ci_high, tolerance = 1e-10)
	expect_equal(es_custom$p_value, es_es$p_value, tolerance = 1e-10)

	sc_es <- simultaneousCIs(fit_es)
	sc_custom <- simultaneousCIs(fit_custom)
	expect_equal(sc_custom$ci, sc_es$ci, tolerance = 1e-10)
	expect_equal(
		sc_custom$adjusted_p_values,
		sc_es$adjusted_p_values,
		tolerance = 1e-10
	)
})

test_that("the accessor stored-slot read is load-bearing (mutation bites)", {
	skip_on_cran()
	sim <- .fm236_sim()
	fit_es <- .fm236_fit(sim, fusion_structure = "event_study")
	D_N <- .fm236_event_study_DN(fit_es)
	fit_custom <- .fm236_fit(
		sim,
		fusion_structure = "cohort",
		fusion_matrix = D_N
	)

	es_custom <- eventStudy(fit_custom)

	# Emptying d_inv_treat to NULL via [<- keeps the slot name and falls back
	# to fusion_structure ("cohort").
	fit_mut <- fit_custom
	fit_mut$internal["d_inv_treat"] <- list(NULL)
	es_mut <- suppressWarnings(eventStudy(fit_mut))

	expect_false(isTRUE(all.equal(es_custom$se, es_mut$se)))
})

test_that(".validate_fusion_matrix() rejects malformed matrices", {
	nt <- 9L
	G <- 3L
	T <- 5L
	D <- diag(nt)

	expect_error(
		fetwfe:::.validate_fusion_matrix(D[, -1], nt, G, T),
		"num_treats x num_treats"
	)
	expect_error(
		fetwfe:::.validate_fusion_matrix(diag(nt + 1L), nt, G, T),
		"expected num_treats = 9"
	)
	expect_error(
		fetwfe:::.validate_fusion_matrix(
			matrix("a", nt, nt),
			nt,
			G,
			T
		),
		"finite numeric matrix"
	)
	bad <- D
	bad[1, 1] <- NA_real_
	expect_error(
		fetwfe:::.validate_fusion_matrix(bad, nt, G, T),
		"finite numeric matrix"
	)
	sing <- matrix(0, nt, nt)
	sing[1, ] <- 1
	expect_error(
		fetwfe:::.validate_fusion_matrix(sing, nt, G, T),
		"singular"
	)
	expect_null(fetwfe:::.validate_fusion_matrix(NULL, nt, G, T))
	expect_identical(
		fetwfe:::.validate_fusion_matrix(D, nt, G, T),
		solve(D)
	)
})

test_that("fetwfe() stops end-to-end on a malformed fusion_matrix", {
	skip_on_cran()
	sim <- .fm236_sim()
	fit <- .fm236_fit(sim)
	nt <- length(fit$treat_inds)

	expect_error(
		.fm236_fit(sim, fusion_matrix = diag(nt)[, -1]),
		"num_treats x num_treats"
	)
	sing <- matrix(0, nt, nt)
	sing[1, ] <- 1
	expect_error(
		.fm236_fit(sim, fusion_matrix = sing),
		"singular"
	)
})

test_that("fusion_matrix's size is the general num_treats count when cohorts adopt in non-consecutive periods (#434)", {
	skip_on_cran()
	coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 1
	)
	sim <- simulateData(
		coefs,
		N = 120,
		sig_eps_sq = 0.5,
		sig_eps_c_sq = 0.5,
		seed = 1
	)
	pd <- sim$pdata
	first_treated <- tapply(
		ifelse(pd[[sim$treatment]] == 1, pd[[sim$time_var]], Inf),
		pd[[sim$unit_var]],
		min
	)
	# Dropping period-3 cohort leaves adoption at periods 2 and 4 of 5:
	# 4 + 2 = 6 effects (consecutive-adoption formula would give 7).
	pd <- pd[
		!pd[[sim$unit_var]] %in% names(first_treated)[first_treated == 3],
	]
	fit_with <- function(fusion_matrix) {
		fetwfe(
			pdata = pd,
			time_var = sim$time_var,
			unit_var = sim$unit_var,
			treatment = sim$treatment,
			response = sim$response,
			covs = sim$covs,
			sig_eps_sq = sim$sig_eps_sq,
			sig_eps_c_sq = sim$sig_eps_c_sq,
			fusion_matrix = fusion_matrix
		)
	}

	expect_identical(length(fit_with(diag(6))$treat_inds), 6L)
	err <- tryCatch(fit_with(diag(7)), error = identity)
	expect_s3_class(err, "error")
	expect_match(conditionMessage(err), "expected num_treats = 6\\b")
	expect_false(grepl("getFirstInds|getTreatInds", conditionMessage(err)))
})

test_that("a well-conditioned fusion_matrix never warns, whatever its scale", {
	# Well-conditioned (rcond = 1) at scale 10 must stay silent.
	nt <- 9L
	G <- 3L
	T <- 5L
	expect_warning(
		fetwfe:::.validate_fusion_matrix(diag(nt) * 10, nt, G, T),
		regexp = NA
	)
})

test_that("a near-singular (but invertible) fusion_matrix warns, not stops", {
	# Invertible but ill-conditioned (rcond ~ 1e-12): warns and returns solve().
	nt <- 9L
	G <- 3L
	T <- 5L
	near_singular <- diag(nt)
	near_singular[1, 1] <- 1e-12
	expect_warning(
		fetwfe:::.validate_fusion_matrix(near_singular, nt, G, T),
		"near-singular"
	)
	expect_equal(
		suppressWarnings(
			fetwfe:::.validate_fusion_matrix(near_singular, nt, G, T)
		),
		solve(near_singular)
	)
})

test_that("a non-default but well-conditioned fusion_matrix still fits end-to-end", {
	skip_on_cran()
	sim <- .fm236_sim()
	fit <- .fm236_fit(sim)
	nt <- length(fit$treat_inds)

	fit_w <- .fm236_fit(sim, fusion_matrix = diag(nt) * 10)
	expect_true(is.finite(fit_w$att_hat))
	expect_equal(dim(fit_w$fusion_matrix), c(nt, nt))
})

# add_ridge = TRUE uses genFullInvFusionTransformMat() with the custom D_N.
test_that("add_ridge = TRUE with a custom event-study D_N reproduces the add_ridge event_study fit", {
	skip_on_cran()
	sim <- .fm236_sim()

	fit_es <- .fm236_fit(
		sim,
		fusion_structure = "event_study",
		add_ridge = TRUE
	)
	D_N <- .fm236_event_study_DN(fit_es)
	fit_custom <- .fm236_fit(
		sim,
		fusion_structure = "cohort",
		fusion_matrix = D_N,
		add_ridge = TRUE
	)

	expect_equal(fit_custom$beta_hat, fit_es$beta_hat, tolerance = 1e-10)
	expect_equal(fit_custom$att_hat, fit_es$att_hat, tolerance = 1e-10)
	expect_equal(fit_custom$att_se, fit_es$att_se, tolerance = 1e-10)
	expect_equal(fit_custom$catt_df, fit_es$catt_df, tolerance = 1e-10)
})

test_that("a custom fusion_matrix composes with each se_type", {
	skip_on_cran()
	sim <- .fm236_sim()
	fit <- .fm236_fit(sim)
	D_N <- .fm236_event_study_DN(fit)

	for (st in c("default", "conservative", "cluster")) {
		f <- suppressWarnings(fetwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = "bic",
			se_type = st,
			fusion_matrix = D_N
		))
		expect_true(is.finite(f$att_hat), info = st)
		expect_equal(dim(f$fusion_matrix), dim(D_N), info = st)
		expect_identical(f$internal$d_inv_treat, solve(D_N), info = st)
	}
})

test_that("a custom fusion_matrix composes with each lambda_selection", {
	skip_on_cran()
	sim <- .fm236_sim()
	fit <- .fm236_fit(sim)
	D_N <- .fm236_event_study_DN(fit)

	for (ls in c("cv", "bic")) {
		f <- suppressWarnings(fetwfeWithSimulatedData(
			sim,
			q = 0.5,
			lambda_selection = ls,
			fusion_matrix = D_N
		))
		expect_true(is.finite(f$att_hat), info = ls)
		expect_identical(f$internal$d_inv_treat, solve(D_N), info = ls)
	}
})
