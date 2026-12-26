library(testthat)
library(fetwfe)

# Ridge augmentation basis in prep_for_etwfe_regression() (identity vs.
# D_inverse) and betwfe(add_ridge = TRUE) basis wiring + att_hat pin.

pdata <- generate_panel_data(N = 30, T = 5, R = 2, seed = 123)

skip_if_not_installed("lme4")
fit_baseline <- betwfe(
	pdata = pdata,
	time_var = "time",
	unit_var = "unit",
	treatment = "treatment",
	response = "y",
	covs = c("cov1", "cov2"),
	add_ridge = FALSE,
	verbose = FALSE
)

first_inds <- fetwfe:::getFirstInds(fit_baseline$R, fit_baseline$T)
num_treats <- length(fit_baseline$treat_inds)

# Rebuild in_sample_counts (never-treated first, then cohorts); not a fit slot.
ret <- fetwfe:::idCohorts(
	df = pdata,
	time_var = "time",
	unit_var = "unit",
	treat_var = "treatment"
)
cohorts <- ret$cohorts
N_treated <- length(unlist(cohorts))
in_sample_counts <- as.integer(c(
	fit_baseline$N - N_treated,
	vapply(cohorts, length, integer(1))
))

test_that("prep_for_etwfe_regression(is_fetwfe = FALSE) augments with identity basis", {
	# Supply stored post-REML variances to skip re-running estOmegaSqrtInv().
	res_false <- fetwfe:::prep_for_etwfe_regression(
		verbose = FALSE,
		sig_eps_sq = fit_baseline$sig_eps_sq,
		sig_eps_c_sq = fit_baseline$sig_eps_c_sq,
		y = fit_baseline$y,
		X_ints = fit_baseline$X_ints,
		X_mod = fit_baseline$X_ints,
		N = fit_baseline$N,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		p = fit_baseline$p,
		num_treats = num_treats,
		add_ridge = TRUE,
		first_inds = first_inds,
		in_sample_counts = in_sample_counts,
		indep_count_data_available = FALSE,
		indep_counts = NA,
		is_fetwfe = FALSE
	)

	n_data_rows <- fit_baseline$N * fit_baseline$T
	aug_rows <- res_false$X_final_scaled[
		(n_data_rows + 1):(n_data_rows + fit_baseline$p),
	]
	expected <- sqrt(res_false$lambda_ridge) * diag(fit_baseline$p)
	# Strip dimnames (diag(p) has none).
	dimnames(aug_rows) <- NULL
	expect_equal(aug_rows, expected, tolerance = 1e-12)
})

test_that("prep_for_etwfe_regression(is_fetwfe = TRUE) augments with standardized-beta D_inverse basis", {
	X_mod <- fetwfe:::transformXintImproved(
		X_int = fit_baseline$X_ints,
		N = fit_baseline$N,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		num_treats = num_treats,
		first_inds = first_inds
	)
	# Use strictly positive sig_eps_c_sq so GLS whitening genuinely differs from
	# identity (fit_baseline$sig_eps_c_sq can hit the 0 REML boundary).
	sig_eps_sq_pos <- fit_baseline$sig_eps_sq
	sig_eps_c_sq_pos <- 0.5
	res_true <- fetwfe:::prep_for_etwfe_regression(
		verbose = FALSE,
		sig_eps_sq = sig_eps_sq_pos,
		sig_eps_c_sq = sig_eps_c_sq_pos,
		y = fit_baseline$y,
		X_ints = fit_baseline$X_ints,
		X_mod = X_mod,
		N = fit_baseline$N,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		p = fit_baseline$p,
		num_treats = num_treats,
		add_ridge = TRUE,
		first_inds = first_inds,
		in_sample_counts = in_sample_counts,
		indep_count_data_available = FALSE,
		indep_counts = NA,
		is_fetwfe = TRUE,
		gls = TRUE
	)

	D_inverse <- fetwfe:::genFullInvFusionTransformMat(
		first_inds = first_inds,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		num_treats = num_treats
	)
	true_col_sds <- function(M) {
		n_m <- nrow(M)
		Mc <- sweep(M, 2L, colMeans(M), "-")
		sds <- sqrt(colSums(Mc^2) / (n_m - 1))
		rms <- sqrt(colSums(M^2) / n_m)
		sds[sds <= 1e-12 * rms] <- 0
		sds
	}
	X_beta_gls <- fetwfe:::.gls_whiten_matrix(
		fit_baseline$X_ints,
		sig_eps_sq = sig_eps_sq_pos,
		sig_eps_c_sq = sig_eps_c_sq_pos,
		N = fit_baseline$N,
		T = fit_baseline$T
	)
	scale_beta <- true_col_sds(X_beta_gls)
	scale_beta_unwhitened <- true_col_sds(fit_baseline$X_ints)
	expect_false(isTRUE(all.equal(scale_beta, scale_beta_unwhitened)))
	scale_theta <- res_true$scale_scale
	expect_false(isTRUE(all.equal(scale_beta, scale_theta)))

	n_data_rows <- fit_baseline$N * fit_baseline$T
	aug_rows <- res_true$X_final_scaled[
		(n_data_rows + 1):(n_data_rows + fit_baseline$p),
	]
	expected <- sqrt(res_true$lambda_ridge) *
		sweep(sweep(D_inverse, 1L, scale_beta, "*"), 2L, scale_theta, "/")
	dimnames(aug_rows) <- NULL
	expect_equal(aug_rows, expected, tolerance = 1e-12)

	# Companion gls = FALSE check verifies scale_beta uses un-whitened X_ints.
	res_ols <- fetwfe:::prep_for_etwfe_regression(
		verbose = FALSE,
		sig_eps_sq = sig_eps_sq_pos,
		sig_eps_c_sq = sig_eps_c_sq_pos,
		y = fit_baseline$y,
		X_ints = fit_baseline$X_ints,
		X_mod = X_mod,
		N = fit_baseline$N,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		p = fit_baseline$p,
		num_treats = num_treats,
		add_ridge = TRUE,
		first_inds = first_inds,
		in_sample_counts = in_sample_counts,
		indep_count_data_available = FALSE,
		indep_counts = NA,
		is_fetwfe = TRUE,
		gls = FALSE
	)
	aug_rows_ols <- res_ols$X_final_scaled[
		(n_data_rows + 1):(n_data_rows + fit_baseline$p),
	]
	expected_ols <- sqrt(res_ols$lambda_ridge) *
		sweep(
			sweep(D_inverse, 1L, scale_beta_unwhitened, "*"),
			2L,
			res_ols$scale_scale,
			"/"
		)
	dimnames(aug_rows_ols) <- NULL
	expect_equal(aug_rows_ols, expected_ols, tolerance = 1e-12)
	expect_false(isTRUE(all.equal(aug_rows_ols, aug_rows)))

	identity_expected <- sqrt(res_true$lambda_ridge) *
		diag(fit_baseline$p)
	expect_false(isTRUE(all.equal(aug_rows, identity_expected)))
	unscaled_expected <- sqrt(res_true$lambda_ridge) * D_inverse
	expect_false(isTRUE(all.equal(aug_rows, unscaled_expected)))
})

test_that("betwfe(add_ridge = TRUE) integration: smoke check + augmentation reconstruction", {
	fit_ridge <- betwfe(
		pdata = pdata,
		time_var = "time",
		unit_var = "unit",
		treatment = "treatment",
		response = "y",
		covs = c("cov1", "cov2"),
		add_ridge = TRUE,
		verbose = FALSE
	)

	expect_s3_class(fit_ridge, "betwfe")
	expect_true(is.finite(fit_ridge$att_hat))
	expect_true(all(is.finite(fit_ridge$beta_hat)))

	res <- fetwfe:::prep_for_etwfe_regression(
		verbose = FALSE,
		sig_eps_sq = fit_ridge$sig_eps_sq,
		sig_eps_c_sq = fit_ridge$sig_eps_c_sq,
		y = fit_ridge$y,
		X_ints = fit_ridge$X_ints,
		X_mod = fit_ridge$X_ints,
		N = fit_ridge$N,
		T = fit_ridge$T,
		G = fit_ridge$G,
		d = fit_ridge$d,
		p = fit_ridge$p,
		num_treats = num_treats,
		add_ridge = TRUE,
		first_inds = first_inds,
		in_sample_counts = in_sample_counts,
		indep_count_data_available = FALSE,
		indep_counts = NA,
		is_fetwfe = FALSE
	)

	n_data_rows <- fit_ridge$N * fit_ridge$T
	aug_rows <- res$X_final_scaled[
		(n_data_rows + 1):(n_data_rows + fit_ridge$p),
	]
	expected <- sqrt(res$lambda_ridge) * diag(fit_ridge$p)
	dimnames(aug_rows) <- NULL
	expect_equal(aug_rows, expected, tolerance = 1e-12)
})

test_that("betwfe(add_ridge = TRUE) builds its ridge rows in the identity basis (recorder)", {
	real <- fetwfe:::.append_ridge_rows
	rec <- new.env(parent = emptyenv())
	rec$is_fetwfe <- list()
	testthat::with_mocked_bindings(
		betwfe(
			pdata = pdata,
			time_var = "time",
			unit_var = "unit",
			treatment = "treatment",
			response = "y",
			covs = c("cov1", "cov2"),
			add_ridge = TRUE,
			verbose = FALSE
		),
		.append_ridge_rows = function(...) {
			a <- list(...)
			rec$is_fetwfe[[length(rec$is_fetwfe) + 1L]] <- a$is_fetwfe
			real(...)
		},
		.package = "fetwfe"
	)
	expect_identical(rec$is_fetwfe, list(FALSE))
})

test_that("betwfe(add_ridge = TRUE) att_hat pin", {
	coefs <- genCoefs(
		G = 2,
		T = 5,
		d = 2,
		density = 0.5,
		eff_size = 4,
		seed = 42
	)
	sim <- simulateData(
		coefs,
		N = 60,
		sig_eps_sq = 16,
		sig_eps_c_sq = 8,
		seed = 42
	)
	# Pin lambda_selection = "bic" (reference value below is from the BIC path).
	fit <- betwfeWithSimulatedData(
		sim,
		add_ridge = TRUE,
		lambda_selection = "bic"
	)

	expect_true(any(fit$beta_hat != 0))

	# 1e-5 absorbs cross-platform grpreg/BLAS float drift.
	expect_equal(fit$att_hat, 3.5145747947, tolerance = 1e-5)
})
