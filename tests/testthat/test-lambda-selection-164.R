# lambda_selection ("cv" default vs. "bic") for fetwfe() and betwfe().

library(testthat)
library(fetwfe)

skip_on_cran()

.lambda_sel_fixture <- function(seed = 2026, N = 120) {
	sim_coefs <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = seed
	)
	simulateData(
		sim_coefs,
		N = N,
		sig_eps_sq = 1,
		sig_eps_c_sq = 0.5,
		seed = seed
	)
}

test_that("default lambda_selection is 'cv'", {
	sim <- .lambda_sel_fixture()
	res <- fetwfeWithSimulatedData(sim)
	expect_identical(res$lambda_selection, "cv")
	expect_identical(res$cv_folds, 10L)
	expect_identical(res$cv_seed, 600L)
})

test_that("default lambda_selection is 'cv' for betwfe too", {
	sim <- .lambda_sel_fixture()
	res <- betwfeWithSimulatedData(sim)
	expect_identical(res$lambda_selection, "cv")
	expect_identical(res$cv_folds, 10L)
	expect_identical(res$cv_seed, 600L)
})

test_that("CV path produces finite att_hat, att_se, lambda_star", {
	sim <- .lambda_sel_fixture()
	res <- fetwfeWithSimulatedData(sim)

	expect_true(is.finite(res$att_hat))
	expect_true(is.finite(res$att_se))
	expect_true(is.finite(res$lambda_star))
	expect_gt(res$att_se, 0)
	expect_gt(res$lambda_star, 0)
	expect_gte(res$lambda_star_model_size, 1L)
})

test_that("CV path is deterministic for the same cv_seed", {
	sim <- .lambda_sel_fixture()
	res1 <- fetwfeWithSimulatedData(sim, cv_seed = 42L)
	res2 <- fetwfeWithSimulatedData(sim, cv_seed = 42L)
	expect_equal(res1$att_hat, res2$att_hat)
	expect_equal(res1$att_se, res2$att_se)
	expect_equal(res1$lambda_star, res2$lambda_star)
	expect_identical(res1$cv_seed, 42L)
})

test_that("CV path with cv_seed = NULL defaults to as.integer(N * T)", {
	sim <- .lambda_sel_fixture(N = 120)
	res_default <- fetwfeWithSimulatedData(sim)
	expect_identical(res_default$cv_seed, 600L)

	res_explicit <- fetwfeWithSimulatedData(sim, cv_seed = 600L)
	expect_equal(res_default$att_hat, res_explicit$att_hat)
})

test_that("CV path varies for different cv_seed values", {
	sim <- .lambda_sel_fixture()
	# Seeds chosen so different fold splits shift the CV-selected lambda.
	res_a <- fetwfeWithSimulatedData(sim, cv_seed = 2L)
	res_b <- fetwfeWithSimulatedData(sim, cv_seed = 3L)
	expect_false(isTRUE(all.equal(res_a$att_hat, res_b$att_hat)))
})

# Reference values pin un-whitened BIC scoring on .lambda_sel_fixture().
test_that("BIC path produces matching results on a small fixed-theta DGP", {
	sim <- .lambda_sel_fixture()
	res <- fetwfeWithSimulatedData(
		sim,
		lambda_selection = "bic",
		lambda.min = 1e-3
	)

	expect_identical(res$lambda_selection, "bic")
	expect_identical(res$cv_folds, NA_integer_)
	expect_identical(res$cv_seed, NA_integer_)

	# 1e-12 tolerance accommodates cross-platform grpreg + BLAS float drift.
	expect_equal(res$att_hat, 0.4479262371086336, tolerance = 1e-12)
	expect_equal(res$att_se, 0.135769631525769, tolerance = 1e-12)
	expect_equal(res$lambda_star, 0.01162611672745107, tolerance = 1e-12)
	# Model size excludes the always-present intercept.
	expect_equal(res$lambda_star_model_size, 17L)
})

test_that("BETWFE BIC path produces matching results", {
	sim <- .lambda_sel_fixture()
	res <- betwfeWithSimulatedData(
		sim,
		lambda_selection = "bic",
		lambda.min = 1e-3
	)

	expect_identical(res$lambda_selection, "bic")
	expect_equal(res$att_hat, 0.5173732205962049, tolerance = 1e-12)
	expect_equal(res$att_se, 0.1386021828443697, tolerance = 1e-12)
	expect_equal(res$lambda_star, 0.007133677418951755, tolerance = 1e-12)
})

test_that("invalid lambda_selection errors cleanly", {
	df <- generate_panel_data()
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			lambda_selection = "aic"
		),
		"lambda_selection must be a single character"
	)
})

test_that("bad lambda_selection + cv_folds + cv_seed surface as a single Invalid inputs block", {
	# Bad arguments are collected together (no early match.arg(lambda_selection)).
	df <- generate_panel_data()
	err <- tryCatch(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			lambda_selection = "aic",
			cv_folds = 1L,
			cv_seed = "not_an_integer"
		),
		error = function(e) conditionMessage(e)
	)
	expect_match(err, "Invalid inputs:")
	expect_match(err, "lambda_selection")
	expect_match(err, "cv_folds")
	expect_match(err, "cv_seed")
})

test_that("cv_folds < 2 errors cleanly", {
	df <- generate_panel_data()
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_folds = 1L
		),
		"cv_folds"
	)
})

test_that("non-integer cv_folds errors cleanly", {
	df <- generate_panel_data()
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_folds = 3.5
		),
		"cv_folds"
	)
})

test_that("invalid cv_seed errors cleanly", {
	df <- generate_panel_data()
	expect_error(
		fetwfe(
			pdata = df,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			covs = c("cov1", "cov2"),
			response = "y",
			cv_seed = "not_an_integer"
		),
		"cv_seed"
	)
})

test_that("glance.fetwfe exposes lambda_selection / cv_folds / cv_seed", {
	skip_if_not_installed("broom")
	sim <- .lambda_sel_fixture()
	res <- fetwfeWithSimulatedData(sim, cv_seed = 42L)
	gl <- broom::glance(res)
	expect_true(all(
		c("lambda_selection", "cv_folds", "cv_seed") %in% names(gl)
	))
	expect_identical(gl$lambda_selection, "cv")
	expect_identical(gl$cv_folds, 10L)
	expect_identical(gl$cv_seed, 42L)

	res_bic <- fetwfeWithSimulatedData(sim, lambda_selection = "bic")
	gl_bic <- broom::glance(res_bic)
	expect_identical(gl_bic$lambda_selection, "bic")
	expect_identical(gl_bic$cv_folds, NA_integer_)
	expect_identical(gl_bic$cv_seed, NA_integer_)
})

test_that("glance.betwfe exposes lambda_selection / cv_folds / cv_seed", {
	skip_if_not_installed("broom")
	sim <- .lambda_sel_fixture()
	res <- betwfeWithSimulatedData(sim, cv_seed = 42L)
	gl <- broom::glance(res)
	expect_true(all(
		c("lambda_selection", "cv_folds", "cv_seed") %in% names(gl)
	))
	expect_identical(gl$lambda_selection, "cv")
})

test_that("betwfe() supports lambda_selection / cv_folds / cv_seed", {
	sim <- .lambda_sel_fixture()
	res_cv <- betwfeWithSimulatedData(sim, lambda_selection = "cv")
	res_bic <- betwfeWithSimulatedData(sim, lambda_selection = "bic")

	expect_identical(res_cv$lambda_selection, "cv")
	expect_identical(res_bic$lambda_selection, "bic")

	res_cv2 <- betwfeWithSimulatedData(sim, cv_seed = 7L)
	res_cv3 <- betwfeWithSimulatedData(sim, cv_seed = 7L)
	expect_equal(res_cv2$att_hat, res_cv3$att_hat)
})

# Fast 10-rep smoke check on CV bias (tolerance absorbs MC error).
test_that("CV path has |bias| < 0.10 on a representative DGP (smoke test)", {
	skip_on_cran()

	template <- genCoefs(
		G = 3,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 2,
		seed = 7777L
	)
	te_truth <- getTes(template)

	n_reps <- 10L
	biases <- numeric(n_reps)
	for (i in seq_len(n_reps)) {
		sim <- simulateData(
			template,
			N = 200,
			sig_eps_sq = 1,
			sig_eps_c_sq = 0.5,
			seed = 13000L + i
		)
		pi_cond <- sim$indep_counts[-1] / sum(sim$indep_counts[-1])
		true_att <- sum(te_truth$actual_cohort_tes * pi_cond)
		res <- fetwfeWithSimulatedData(sim)
		biases[i] <- res$att_hat - true_att
	}
	mean_bias <- mean(biases)
	expect_lt(abs(mean_bias), 0.10)
})

test_that("CV path preserves caller's .Random.seed (#177)", {
	sim <- .lambda_sel_fixture()
	set.seed(42L)
	before <- runif(3L)
	set.seed(42L)
	invisible(fetwfeWithSimulatedData(sim))
	after <- runif(3L)
	expect_identical(before, after)
})

test_that("BIC path preserves caller's .Random.seed (#177)", {
	sim <- .lambda_sel_fixture()
	set.seed(42L)
	before <- runif(3L)
	set.seed(42L)
	invisible(fetwfeWithSimulatedData(sim, lambda_selection = "bic"))
	after <- runif(3L)
	expect_identical(before, after)
})

test_that("CV path composes with se_type = 'cluster' and with add_ridge", {
	sim <- .lambda_sel_fixture()

	res_cl <- fetwfeWithSimulatedData(sim, se_type = "cluster")
	expect_identical(res_cl$lambda_selection, "cv")
	expect_identical(res_cl$se_type, "cluster")
	expect_true(is.finite(res_cl$att_hat))
	expect_true(is.finite(res_cl$att_se))
	expect_gt(res_cl$att_se, 0)

	res_ridge <- fetwfeWithSimulatedData(sim, add_ridge = TRUE)
	expect_identical(res_ridge$lambda_selection, "cv")
	expect_true(is.finite(res_ridge$att_hat))
	expect_true(is.finite(res_ridge$att_se))
})

test_that("cv path honors lambda.max / lambda.min / nlambda without ignoring them (#701)", {
	sim <- .lambda_sel_fixture()
	res_lmax <- expect_no_warning(
		fetwfeWithSimulatedData(sim, lambda.max = 5)
	)
	expect_equal(res_lmax$lambda.max, 5, tolerance = 1e-10)
	expect_equal(res_lmax$lambda.min, 5 * 1e-3, tolerance = 1e-10)

	res_nl <- expect_no_warning(
		fetwfeWithSimulatedData(sim, nlambda = 50L)
	)
	expect_identical(res_nl$lambda_selection, "cv")

	res_lmin <- expect_no_warning(
		betwfeWithSimulatedData(sim, lambda.min = 1e-4)
	)
	expect_equal(
		res_lmin$lambda.min / res_lmin$lambda.max,
		1e-4,
		tolerance = 1e-10
	)
	expect_no_warning(
		fetwfeWithSimulatedData(sim, lambda_selection = "bic", lambda.max = 5)
	)
	expect_no_warning(fetwfeWithSimulatedData(sim))
})
