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

	# Edge-case scale_beta clamping in prep_for_etwfe_regression(gls = TRUE):
	# (a) constant 1/3 column produces GLS centering dust clamped to exact 0,
	# (b) 1e-13-scaled varying column retains its nonzero scale_beta row,
	# (c) 1e4-offset varying column retains its nonzero scale_beta row.
	X_ints_edge <- fit_baseline$X_ints
	X_ints_edge[, 1L] <- 1 / 3
	X_ints_edge[, 2L] <- X_ints_edge[, 2L] * 1e-13
	X_ints_edge[, 3L] <- 1e4 + X_ints_edge[, 3L]
	X_mod_edge <- fetwfe:::transformXintImproved(
		X_int = X_ints_edge,
		N = fit_baseline$N,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		num_treats = num_treats,
		first_inds = first_inds
	)
	res_edge <- fetwfe:::prep_for_etwfe_regression(
		verbose = FALSE,
		sig_eps_sq = sig_eps_sq_pos,
		sig_eps_c_sq = sig_eps_c_sq_pos,
		y = fit_baseline$y,
		X_ints = X_ints_edge,
		X_mod = X_mod_edge,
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
	aug_edge <- res_edge$X_final_scaled[
		(n_data_rows + 1):(n_data_rows + fit_baseline$p),
	]
	dimnames(aug_edge) <- NULL
	expect_identical(max(abs(aug_edge[1L, ])), 0)
	expect_gt(max(abs(aug_edge[2L, ])), 0)
	expect_gt(max(abs(aug_edge[3L, ])), 0)
	X_beta_edge_gls <- fetwfe:::.gls_whiten_matrix(
		X_ints_edge,
		sig_eps_sq = sig_eps_sq_pos,
		sig_eps_c_sq = sig_eps_c_sq_pos,
		N = fit_baseline$N,
		T = fit_baseline$T
	)
	expected_edge <- sqrt(res_edge$lambda_ridge) *
		sweep(
			sweep(D_inverse, 1L, true_col_sds(X_beta_edge_gls), "*"),
			2L,
			res_edge$scale_scale,
			"/"
		)
	expect_equal(aug_edge, expected_edge, tolerance = 1e-12)

	# .append_ridge_rows() rejects negative scale_beta entries.
	expect_error(fetwfe:::.append_ridge_rows(
		X_scaled = res_true$X_final_scaled[seq_len(n_data_rows), ],
		y_gls = res_true$y_final[seq_len(n_data_rows)],
		p = fit_baseline$p,
		add_ridge = TRUE,
		is_fetwfe = TRUE,
		first_inds = first_inds,
		T = fit_baseline$T,
		G = fit_baseline$G,
		d = fit_baseline$d,
		num_treats = num_treats,
		N = fit_baseline$N,
		scale_beta = rep(-1, fit_baseline$p),
		scale_theta = res_true$scale_scale
	))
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
	# Pin lambda_selection = "bic" and lambda.min = 1e-3 for the reference value.
	fit <- betwfeWithSimulatedData(
		sim,
		add_ridge = TRUE,
		lambda_selection = "bic",
		lambda.min = 1e-3
	)

	expect_true(any(fit$beta_hat != 0))

	# 1e-5 absorbs cross-platform grpreg/BLAS float drift.
	expect_equal(fit$att_hat, 3.5145747947, tolerance = 1e-5)
})
